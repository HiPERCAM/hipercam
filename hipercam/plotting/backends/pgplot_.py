"""
PGPLOT backend (requires trm.pgplot).

This reproduces the drawing sequences of hipercam's original PGPLOT code
(the former hipercam.pgp module and the light curve 'Panel' class formerly
in hipercam.reduction) so that plots look as they always have. The one
deliberate difference is that line width and style are set explicitly for
everything drawn, rather than leaking from one plot element to the next.

The style's sizes, in points, are converted to PGPLOT's character heights
and line widths (see _ch, _mch and _lw).

PGPLOT draws immediately; it cannot remove items once drawn. Image panels
are therefore simply painted over by the next image. XY panels keep their
data so that the whole device can be erased and re-drawn when plot limits
change, as the original light-curve plotting did.
"""

import math
import os
import time
import warnings

import numpy as np
from trm import pgplot as pg

from ..base import Figure, ImagePanel, XYPanel, Series
from ..buffers import SeriesData
from ..cmaps import is_default
from ..layout import grid_shape
from ..primitives import Polyline, Circle, Arrow, Markers, Text
from ..scaling import ccd_image
from ..style import COLOURS, LineStyle, Params, Symbol, rgb

#: pgcurs reports mouse buttons as these keys
BUTTONS = {"A": "left", "D": "middle", "X": "right"}

#: PGPLOT device types for the file types it can write
FILE_DEVICES = {"png": "png", "ps": "cps"}

#: PGPLOT's marker numbers for the style's symbols
PG_SYMBOLS = {
    Symbol.DOT: 1,
    Symbol.PLUS: 2,
    Symbol.STAR: 3,
    Symbol.CIRCLE: 4,
    Symbol.CROSS: 5,
    Symbol.SQUARE: 6,
    Symbol.OPEN_TRIANGLE: 7,
    Symbol.FILLED_CIRCLE: 17,
}

#: PGPLOT's line styles for the style's line styles
PG_LINE_STYLES = {
    LineStyle.SOLID: 1,
    LineStyle.DASHED: 2,
    LineStyle.DOT_DASH: 3,
    LineStyle.DOTTED: 4,
}

#: points per unit of PGPLOT character height, for text: PGPLOT's characters
#: are 1/40 of the height of the view surface, roughly 10 points in a window
#: of the usual size
PT_PER_CH = 10.0

#: points per unit of PGPLOT character height, for markers, which are
#: roughly half as wide as the characters are high
MARKER_PT_PER_CH = 5.0

#: points per PGPLOT line-width unit (0.005 inch)
PT_PER_LW = 0.36

#: PGPLOT line width of bold text
BOLD_LW = 5

#: numbers of the on-screen windows (PGPLOT's '1/xs', '2/xs', ...) by title,
#: given in the order the titles are first used
_windows = {}


def _f32(a):
    return np.ascontiguousarray(a, dtype=np.float32)


def _ch(fs):
    """PGPLOT character height of a font size in points."""
    return fs / PT_PER_CH


def _mch(ms):
    """PGPLOT character height of a marker size in points."""
    return ms / MARKER_PT_PER_CH


def _lw(lw):
    """PGPLOT line width (an integer, at least 1) of a width in points."""
    return max(1, int(round(lw / PT_PER_LW)))


class PgplotFigure(Figure):
    """A PGPLOT window or file. 'spec' is the PGPLOT device name."""

    def __init__(self, spec, interactive, width, height, default_size=None):
        self.interactive = interactive
        # PGdevice keeps track of the device id (for select / close)
        self._dev = pg.PGdevice(spec)
        # hipercam's named colours, in order, so that white (0) and black
        # (1) are PGPLOT's background and foreground; other colours are
        # added as they are used (see _ci)
        self._cis = {}
        for name in COLOURS:
            self._ci(name)
        if not (width > 0 and height > 0) and default_size is not None:
            width, height = default_size
        if width > 0 and height > 0:
            pg.pgpap(width, height / width)
        self._buffered = False
        self._imgpanels = []
        self._xypanels = []
        self._dirty = False
        self._closed = False

    def _ci(self, colour):
        """The PGPLOT colour index of a colour (a name or (r,g,b)), set up
        the first time the colour is used."""
        colour = tuple(rgb(colour))
        if colour not in self._cis:
            ci = len(self._cis)
            pg.pgscr(ci, *colour)
            self._cis[colour] = ci
        return self._cis[colour]

    def _select(self):
        """Selects the device, starting buffering if not already."""
        self._dev.select()
        if not self._buffered:
            pg.pgbbuf()
            self._buffered = True

    def _flush(self):
        if self._buffered:
            self._dev.select()
            pg.pgebuf()
            self._buffered = False

    def image_panels(self, titles, nx, region, cmap=None):
        P = Params
        if not is_default(cmap):
            warnings.warn(
                f"the PGPLOT plotting backend can only show greyscale images;"
                f" colour map '{cmap}' ignored"
            )
        self._select()
        nx, ny = grid_shape(len(titles), nx)
        self._grid = (nx, ny)
        self._limits = xlo, xhi, ylo, yhi = region
        pg.pgsubp(nx, ny)
        panels = []
        for n, title in enumerate(titles):
            pg.pgsci(self._ci(P["axis.col"]))
            pg.pgsch(_ch(P["axis.number.fs"]))
            pg.pgenv(xlo, xhi, ylo, yhi, 1, 0)
            pg.pgsci(self._ci(P["axis.label.col"]))
            pg.pgsch(_ch(P["axis.label.fs"]))
            pg.pglab("X", "Y", title)
            panels.append(PgplotImagePanel(self, n % nx + 1, n // nx + 1))
        self._imgpanels = panels
        return panels

    def cursor(self, x, y, panel=0):
        start = self._imgpanels[panel]
        x, y, key = start.cursor(x, y)

        # pgcurs returns coordinates in the frame of the starting panel,
        # extrapolated beyond it. All panels have the same viewport within
        # their part of the view surface and the same limits, so the panel
        # under the cursor follows from where the position falls in units
        # of the panel size.
        xlo, xhi, ylo, yhi = self._limits
        vx1, vx2, vy1, vy2 = pg.pgqvp(0)
        u = vx1 + (x - xlo) / (xhi - xlo) * (vx2 - vx1)
        v = vy1 + (y - ylo) / (yhi - ylo) * (vy2 - vy1)
        du, dv = math.floor(u), math.floor(v)
        # panel rows are numbered from the top
        ix, iy = start.ix + du, start.iy - dv
        nx, ny = self._grid
        n = (iy - 1) * nx + (ix - 1)
        if (du or dv) and 1 <= ix <= nx and 1 <= iy <= ny and n < len(self._imgpanels):
            x = xlo + (u - du - vx1) / (vx2 - vx1) * (xhi - xlo)
            y = ylo + (v - dv - vy1) / (vy2 - vy1) * (yhi - ylo)
            panel = n
        return (panel, x, y, key)

    def xy_panels(self, specs, xlabel=""):
        P = Params
        self._select()

        # standard viewport, with room for the labels
        pg.pgsch(_ch(max(P["xy.axis.label.fs"], P["xy.axis.number.fs"])))
        pg.pgvstd()
        xv1, xv2, yv1, yv2 = pg.pgqvp()
        total = sum(spec.height for spec in specs)
        scale = (yv2 - yv1) / total

        # work from the bottom up; only the bottom panel has X numbers / label
        panels = []
        ylo = yv1
        for n, spec in enumerate(reversed(specs)):
            yhi = ylo + scale * spec.height
            bottom = n == 0
            panels.append(
                PgplotXYPanel(
                    self, (xv1, xv2, ylo, yhi), xlabel if bottom else "", spec.ylabel,
                    "bcnst" if bottom else "bcst", "bcnst",
                    spec.x1, spec.x2, spec.y1, spec.y2,
                )
            )
            ylo = yhi
        panels.reverse()
        self._xypanels = panels
        for panel in panels:
            panel.plot()
        return panels

    def _draw(self, prims):
        """Draws primitives in the current panel."""
        for p in prims:
            if isinstance(p, Polyline):
                pg.pgsci(self._ci(p.col))
                pg.pgslw(_lw(p.lw))
                pg.pgsls(PG_LINE_STYLES[p.ls])
                pg.pgline(_f32(p.x), _f32(p.y))
            elif isinstance(p, Circle):
                pg.pgsfs(2)
                pg.pgsci(self._ci(p.col))
                pg.pgslw(_lw(p.lw))
                pg.pgsls(PG_LINE_STYLES[p.ls])
                pg.pgcirc(p.x, p.y, p.r)
            elif isinstance(p, Arrow):
                pg.pgsci(self._ci(p.col))
                pg.pgslw(_lw(p.lw))
                pg.pgsls(1)
                pg.pgarro(p.x1, p.y1, p.x2, p.y2)
            elif isinstance(p, Markers):
                pg.pgsci(self._ci(p.col))
                pg.pgsch(_mch(p.ms))
                pg.pgslw(1)
                pg.pgpt(_f32(p.x), _f32(p.y), PG_SYMBOLS[p.symbol])
            elif isinstance(p, Text):
                # no box (Text.box): trm.pgplot has neither pgstbg (text
                # background) nor pgqtxt (to measure the text for one)
                pg.pgsci(self._ci(p.col))
                pg.pgsch(_ch(p.fs))
                pg.pgslw(BOLD_LW if p.bold else 1)
                pg.pgptxt(p.x, p.y, p.angle, p.fjust, p.text)
            else:
                raise TypeError(f"unrecognised primitive {p!r}")
        pg.pgslw(1)
        pg.pgsls(1)

    def _replot(self):
        """Erases the device and re-draws all XY panels."""
        self._select()
        pg.pgeras()
        for panel in self._xypanels:
            panel.plot()
            for series in panel._series:
                series._draw(0)
            self._draw(panel._overlays)
        self._dirty = False

    def refresh(self):
        if self._xypanels:
            if self._dirty:
                self._replot()
            else:
                for panel in self._xypanels:
                    for series in panel._series:
                        if series._ndrawn < len(series._data):
                            panel.select()
                            series._draw(series._ndrawn)
        self._flush()

    def idle(self, seconds):
        self.refresh()
        if seconds > 0:
            time.sleep(seconds)

    def close(self):
        if not self._closed:
            self.refresh()
            self._dev.close()
            self._closed = True


class PgplotImagePanel(ImagePanel):
    def __init__(self, figure, ix, iy):
        self.figure = figure
        self.ix = ix
        self.iy = iy

    def _select(self):
        self.figure._select()
        pg.pgpanl(self.ix, self.iy)

    def show_ccd(self, ccd, vmin, vmax):
        P = Params
        image = ccd_image(ccd)
        self._select()
        pg.pgslw(1)
        pg.pgsls(1)
        pg.pgsfs(2)
        for wimg in image.windows:
            left, right, bottom, top = wimg.extent
            ny, nx = wimg.data.shape
            xbin = (right - left) / nx
            ybin = (top - bottom) / ny
            tr = [left + xbin / 2, xbin, 0, bottom + ybin / 2, 0, ybin]
            pg.pggray(wimg.data, vmax, vmin, tr)

            pg.pgsci(self.figure._ci(P["win.box.col"]))
            pg.pgrect(left, right, bottom, top)
            if wimg.label != "":
                pg.pgsci(self.figure._ci(P["win.label.col"]))
                pg.pgsch(_ch(P["win.label.fs"]))
                pg.pgptxt(left, bottom, 0, 1.3, wimg.label)

        pg.pgsci(self.figure._ci(P["ccd.box.col"]))
        pg.pgrect(0.5, image.nxtot + 0.5, 0.5, image.nytot + 0.5)

    def draw(self, primitives):
        self._select()
        self.figure._draw(primitives)

    def clear_overlays(self):
        # PGPLOT cannot remove items; the next image paints over them
        pass

    def cursor(self, x, y):
        fig = self.figure
        fig._flush()
        fig._dev.select()
        pg.pgpanl(self.ix, self.iy)
        x, y, key = pg.pgcurs(x, y)
        # PGPLOT cannot tell a button from its key (typing 'A' counts as the
        # left button)
        return (x, y, BUTTONS.get(key, key))


class PgplotXYPanel(XYPanel):
    """Reproduces the original light curve 'Panel' class of reduction.py."""

    def __init__(self, figure, viewport, xlabel, ylabel, xopt, yopt, x1, x2, y1, y2):
        self.figure = figure
        self.xv1, self.xv2, self.yv1, self.yv2 = viewport
        self.xlabel = xlabel
        self.ylabel = ylabel
        self.xopt = xopt
        self.yopt = yopt
        self.x1, self.x2, self.y1, self.y2 = x1, x2, y1, y2
        self._series = []
        self._overlays = []

    def _window(self):
        # avoid invalid limits warnings from PGPLOT
        x1, x2 = (0, 1) if self.x1 == self.x2 else (self.x1, self.x2)
        y1, y2 = (0, 1) if self.y1 == self.y2 else (self.y1, self.y2)
        return x1, x2, y1, y2

    def plot(self):
        """Draws the axes."""
        P = Params
        self.figure._select()
        pg.pgsci(self.figure._ci(P["axis.col"]))
        pg.pgsch(_ch(P["xy.axis.number.fs"]))
        pg.pgsvp(self.xv1, self.xv2, self.yv1, self.yv2)
        pg.pgswin(*self._window())
        pg.pgbox(self.xopt, 0, 0, self.yopt, 0, 0)
        pg.pgsci(self.figure._ci(P["axis.label.col"]))
        pg.pgsch(_ch(P["xy.axis.label.fs"]))
        pg.pglab(self.xlabel, self.ylabel, "")

    def select(self):
        self.figure._select()
        pg.pgsvp(self.xv1, self.xv2, self.yv1, self.yv2)
        pg.pgswin(*self._window())

    def series(self, dcol, ecol=None, ms=None):
        s = PgplotSeries(self, dcol, ecol, Params["lc.symbol.ms"] if ms is None else ms)
        self._series.append(s)
        return s

    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        old = (self.x1, self.x2, self.y1, self.y2)
        self.x1 = self.x1 if x1 is None else x1
        self.x2 = self.x2 if x2 is None else x2
        self.y1 = self.y1 if y1 is None else y1
        self.y2 = self.y2 if y2 is None else y2
        if (self.x1, self.x2, self.y1, self.y2) != old:
            self.figure._dirty = True

    def pan(self, dx):
        self.set_limits(self.x1 + dx, self.x2 + dx)

    def draw(self, primitives):
        self._overlays += list(primitives)
        self.figure._dirty = True

    def clear_overlays(self):
        if self._overlays:
            self._overlays = []
        self.figure._dirty = True


class PgplotSeries(Series):
    def __init__(self, panel, dcol, ecol, ms):
        self.panel = panel
        self.dcol = dcol
        self.ecol = ecol
        self.ms = ms
        self._data = SeriesData()
        self._ndrawn = 0

    def append(self, t, f, fe, symb):
        self._data.append(t, f, fe, symb)

    def set_data(self, t, f, fe, symb):
        self._data.set(t, f, fe, symb)
        self._ndrawn = 0
        self.panel.figure._dirty = True

    def trim(self, tmin):
        n = len(self._data)
        self._data.trim(tmin)
        self._ndrawn = max(0, self._ndrawn - (n - len(self._data)))

    def _draw(self, i0):
        """Draws points from index i0 onwards in the current panel."""
        fig = self.panel.figure
        d = self._data
        t = _f32(d.t[i0:])
        f = _f32(d.f[i0:])
        fe = _f32(d.fe[i0:])
        symb = d.symb[i0:]
        if len(t):
            if self.ecol is not None:
                pg.pgsci(fig._ci(self.ecol))
                pg.pgslw(_lw(Params["lc.error.lw"]))
                pg.pgerry(t, f - fe, f + fe, 0)
                pg.pgslw(1)
            pg.pgsci(fig._ci(self.dcol))
            pg.pgsch(_mch(self.ms))
            for s in np.unique(symb):
                ok = symb == s
                pg.pgpt(t[ok], f[ok], PG_SYMBOLS[int(s)])
        self._ndrawn = len(d)


def open_pgplot_figure(title, geometry, plotfile=None, default_size=None):
    """Factory for the 'pgplot' backend (see hipercam.plotting). PGPLOT
    cannot title its windows, so each title is given a window number of its
    own instead. Nor can it place them, so only the size in 'geometry' is
    used; and trm.pgplot offers no way to ask a window's size, so figures
    report no geometry for window memory."""
    width, height = geometry[:2]
    if plotfile is None:
        number = _windows.setdefault(title, len(_windows) + 1)
        return PgplotFigure(f"{number}/xs", True, width, height, default_size)
    ftype = os.path.splitext(plotfile)[1][1:].lower()
    if ftype not in FILE_DEVICES:
        raise ValueError(
            f"the pgplot plotting backend cannot write '{plotfile}': its file"
            f" types are {', '.join(FILE_DEVICES)}"
        )
    return PgplotFigure(
        f"{plotfile}/{FILE_DEVICES[ftype]}", False, width, height, default_size
    )
