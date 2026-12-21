"""
matplotlib backend ('matplotlib'), the one ``auto`` uses unless the
optional Qt plotting is installed, and the one that writes files of the
types the Qt backend cannot.

Windows are ordinary pyplot figures, drawn with matplotlib's blitting (the
:class:`~hipercam.plotting.mpl.animation.AnimationManager` of the
light-curve and image plots that ``reduce`` and ``nrtplot`` drew directly
with matplotlib before): whatever changes from frame to frame is animated,
drawn over a saved background without redrawing the rest of the figure:
the images, the outlines and labels of their windows, the series of points,
and the overlays. The axes are in the background, which is drawn again only
when they change (e.g. new limits for XY panels as data arrive), as
redrawing their ticks and numbers takes longer than everything else in a
light-curve plot. Images are drawn with the functions of
:mod:`~hipercam.plotting.mpl.draw` that the static plotting scripts use.

Windows remember their size, and their position with the Qt, Tk and wx
matplotlib backends (see :mod:`~hipercam.plotting.mpl.windows`). They close
when the program ends: :meth:`MplFigure.hold` waits until the user has
closed them. With a matplotlib backend that cannot show windows (e.g. Agg,
as on a machine without a display), figures draw but show nothing, and are
not interactive.

A file-only figure is a plain :class:`matplotlib.figure.Figure`, with no
window, saved when it is closed.
"""

import weakref

import numpy as np

from ..base import Figure, ImagePanel, XYPanel, Series
from ..buffers import SeriesData
from ..cmaps import is_default, lut
from ..layout import grid_shape
from ..style import Params, Symbol, rgb
from .animation import AnimationManager
from .draw import marker_style, plot_ccd, plot_primitives
from .windows import get_window_position, set_window_position

#: how matplotlib's mouse buttons are reported (see Figure.cursor)
BUTTONS = {1: "left", 2: "middle", 3: "right"}

#: the light-curve plots' margins, as fractions of the figure (from the
#: light-curve plot reduce drew directly with matplotlib before)
XY_MARGINS = dict(left=0.13, right=0.98, bottom=0.1, top=0.98)

#: the standard greyscale, white for low values
GREYS = "Greys"

#: the figures with windows, for MplFigure.hold
_windows = weakref.WeakSet()


def _labels(prefix):
    """Keyword arguments for the axis labels of panels of a kind: image
    panels (prefix '') or XY panels ('xy.')."""
    return dict(color=rgb(Params["axis.label.col"]), fontsize=Params[prefix + "axis.label.fs"])


class _Blitter(AnimationManager):
    """Draws a figure's animated artists over its saved background."""

    def __init__(self, figure):
        self.figure = figure
        super().__init__(figure.fig)

    def draw_artists(self):
        self.figure._draw_animated()

    def update(self):
        self.refresh(redraw=True)


class MplFigure(Figure):
    """A matplotlib window, or a file written when the figure is closed.

    The figure keeps track of what needs drawing: everything ('stale', after
    panels or new image artists are added, which may change the layout, or
    limits are changed); the animated artists, over the background ('dirty',
    after anything has changed that must be erased: an image, overlays,
    points removed); or just the points appended to series since they were
    last drawn, over what is shown already, as PGPLOT draws them.
    :meth:`refresh` does it.
    """

    def __init__(self, title, geometry, plotfile=None, default_size=None):
        width, height, xpos, ypos = geometry
        if not (width > 0 and height > 0):
            width, height = default_size or (0, 0)
        figsize = (width, height) if width > 0 and height > 0 else None
        self.plotfile = plotfile
        self._closed = False
        # set when the user closes the window, with its geometry then
        self._window_closed = False
        self._closed_geometry = None
        self._image_panels = []
        self._xy_panels = []
        self._stale = True
        self._dirty = False
        # keys pressed over image panels while no cursor is waiting, as
        # (panel, x, y, key); and the cursor waiting, if any
        self._events = []
        self._waiting = None

        if plotfile is not None:
            from matplotlib.figure import Figure as MatplotlibFigure

            self.fig = MatplotlibFigure(figsize=figsize)
            self.interactive = False
            self._blitter = None
            return

        import matplotlib.pyplot as plt

        self.fig = plt.figure(figsize=figsize)
        self.fig.set_label(title)
        canvas = self.fig.canvas
        manager = canvas.manager
        manager.set_window_title(title)
        # windows only where matplotlib's backend can show them (not Agg)
        self.interactive = canvas.required_interactive_framework is not None
        # matplotlib's own keys ('q' closes the window, 's' saves it, 'l'
        # makes the Y axis logarithmic ...) would get in the way of the
        # programs' (its toolbar still offers the useful ones)
        if getattr(manager, "key_press_handler_id", None) is not None:
            canvas.mpl_disconnect(manager.key_press_handler_id)
        canvas.mpl_connect("key_press_event", self._on_key)
        canvas.mpl_connect("button_press_event", self._on_click)
        canvas.mpl_connect("motion_notify_event", self._on_move)
        canvas.mpl_connect("close_event", self._on_close)
        self._blitter = _Blitter(self)
        _windows.add(self)
        if self.interactive:
            if xpos is not None and ypos is not None:
                set_window_position(self.fig, xpos, ypos)
            manager.show()
            canvas.flush_events()

    @property
    def live_events(self):
        return self.interactive

    @property
    def is_open(self):
        return not (self._closed or self._window_closed)

    def _window_geometry(self):
        width, height = self.fig.get_size_inches()
        xpos, ypos = get_window_position(self.fig) or (None, None)
        return (float(width), float(height), xpos, ypos)

    def geometry(self):
        if self._window_closed:
            return self._closed_geometry
        if self._closed or not self.interactive:
            return None
        return self._window_geometry()

    def image_panels(self, titles, nx, region, cmap=None):
        cmap = GREYS if is_default(cmap) else cmap
        # (an unknown colour map is a ValueError now, rather than when drawn)
        lut(cmap)
        animated = self.plotfile is None
        nx, ny = grid_shape(len(titles), nx)
        xlo, xhi, ylo, yhi = region
        labels = _labels("")
        panels = []
        first = None
        for n, title in enumerate(titles):
            # pan and zoom in one panel applies to all
            ax = self.fig.add_subplot(ny, nx, n + 1, sharex=first, sharey=first)
            first = first or ax
            ax.set_aspect("equal", adjustable="box")
            ax.set_autoscale_on(False)
            ax.set_xlim(xlo, xhi)
            ax.set_ylim(ylo, yhi)
            ax.tick_params(labelsize=Params["axis.number.fs"])
            ax.set_title(title, **labels)
            ax.set_xlabel("X", **labels)
            ax.set_ylabel("Y", **labels)
            panels.append(MplImagePanel(self, ax, n, cmap, animated))
        # laid out again whenever the window is drawn in full (e.g. resized)
        self.fig.set_layout_engine("tight")
        self._image_panels = panels
        self._stale = True
        return list(panels)

    def _hit(self, event):
        """(panel, x, y) of the image panel a mouse event happened over, or
        None."""
        for panel in self._image_panels:
            if event.inaxes is panel.ax and event.xdata is not None:
                return (panel.number, float(event.xdata), float(event.ydata))
        return None

    def _finish(self, reply):
        """Ends the cursor waiting, with 'reply', (panel, x, y, key)."""
        self._waiting["reply"] = reply
        self.fig.canvas.stop_event_loop()

    def _on_key(self, event):
        # a key ends the cursor, at the last position over a panel it
        # waits in if pressed elsewhere; otherwise single characters typed
        # over image panels are kept for events()
        key = event.key
        if key is None or len(key) != 1:
            return
        hit = self._hit(event)
        wait = self._waiting
        if wait is not None:
            if hit is None or hit[0] not in wait["panels"]:
                hit = wait["last"]
            self._finish(hit + (key,))
        elif hit is not None and key.isprintable():
            self._events.append(hit + (key,))

    def _on_click(self, event):
        # a click over a panel the cursor waits in ends it, unless the
        # toolbar is panning or zooming
        wait = self._waiting
        toolbar = getattr(self.fig.canvas, "toolbar", None)
        if wait is None or event.button not in BUTTONS or (toolbar is not None and toolbar.mode):
            return
        hit = self._hit(event)
        if hit is not None and hit[0] in wait["panels"]:
            self._finish(hit + (BUTTONS[event.button],))

    def _on_move(self, event):
        wait = self._waiting
        if wait is not None:
            hit = self._hit(event)
            if hit is not None and hit[0] in wait["panels"]:
                wait["last"] = hit

    def _on_close(self, event):
        if self._closed or self._window_closed:
            # closed by the program, or already noted
            return
        self._closed_geometry = self._window_geometry()
        self._window_closed = True
        if self._waiting is not None:
            self._finish(self._waiting["last"] + ("q",))

    def _cursor(self, panels, panel, x, y):
        """Waits for a key or click over any of the image panels numbered
        in 'panels', starting at (x, y) in panel 'panel'. Returns (panel, x,
        y, key)."""
        if not self.interactive or not self.is_open:
            return (panel, x, y, "q")
        from matplotlib.backend_tools import Cursors

        self.refresh()
        canvas = self.fig.canvas
        self._waiting = wait = dict(panels=panels, last=(panel, x, y), reply=None)
        canvas.set_cursor(Cursors.SELECT_REGION)
        try:
            canvas.start_event_loop(0)
        finally:
            self._waiting = None
            if self.is_open:
                canvas.set_cursor(Cursors.POINTER)
        return wait["reply"] or wait["last"] + ("q",)

    def cursor(self, x, y, panel=0):
        return self._cursor(range(len(self._image_panels)), panel, x, y)

    def events(self):
        if not self.interactive or not self.is_open:
            return []
        self.fig.canvas.flush_events()
        events, self._events = self._events, []
        return events

    def xy_panels(self, specs, xlabel=""):
        axs = self.fig.subplots(
            len(specs), 1, sharex=True, squeeze=False,
            gridspec_kw=dict(height_ratios=[spec.height for spec in specs], hspace=0),
        )[:, 0]
        self.fig.subplots_adjust(**XY_MARGINS)
        animated = self.plotfile is None
        panels = []
        for n, (ax, spec) in enumerate(zip(axs, specs)):
            bottom = n == len(specs) - 1
            panels.append(MplXYPanel(self, ax, spec, xlabel if bottom else "", animated))
        self._xy_panels = panels
        self._stale = True
        return list(panels)

    def _animated(self):
        """The artists drawn over the background, in the order drawn."""
        for panel in self._image_panels:
            yield from panel._animated()
        for panel in self._xy_panels:
            yield from panel._animated()

    def _draw_animated(self):
        """Draws all the animated artists (over the background)."""
        for panel in self._xy_panels:
            panel._update()
        for artist in self._animated():
            self.fig.draw_artist(artist)
        for panel in self._xy_panels:
            for series in panel._series:
                series._ndrawn = len(series.data)

    def refresh(self):
        if not self.is_open or self._blitter is None:
            return
        canvas = self.fig.canvas
        if self._stale:
            # (the draw saves the background and draws the animated artists
            # over it: see AnimationManager)
            self._stale = self._dirty = False
            canvas.draw()
            canvas.flush_events()
        elif self._dirty:
            self._dirty = False
            self._blitter.refresh(redraw=True)
        else:
            new = [
                series for panel in self._xy_panels for series in panel._series
                if series._ndrawn < len(series.data)
            ]
            for series in new:
                series._draw_new()
            if new:
                canvas.blit(self.fig.bbox)
            canvas.flush_events()

    def idle(self, seconds):
        self.refresh()
        if seconds > 0:
            if self.interactive and self.is_open:
                self.fig.canvas.start_event_loop(seconds)
            else:
                import time

                time.sleep(seconds)

    def hold(self):
        if not (self.interactive and self.is_open):
            return
        import matplotlib.pyplot as plt

        self.refresh()
        print("Close the plot windows (or hit ctrl-C) to finish.")
        # until every window is closed (so later figures' holds return at
        # once), or ctrl-C, which then closes them all (rather than ending
        # the program with a traceback)
        try:
            plt.show()
        except KeyboardInterrupt:
            # (noting each window's geometry before it goes, as not every
            # matplotlib backend reports windows closed by the program)
            for figure in list(_windows):
                figure._on_close(None)
            plt.close("all")

    def close(self):
        if self._closed:
            return
        self._closed = True
        if self.plotfile is not None:
            for panel in self._xy_panels:
                panel._update()
            self.fig.savefig(self.plotfile)
        else:
            import matplotlib.pyplot as plt

            plt.close(self.fig)


class MplImagePanel(ImagePanel):
    def __init__(self, figure, ax, number, cmap, animated):
        self.figure = figure
        self.ax = ax
        self.number = number
        self.cmap = cmap
        self.animated = animated
        # the artists of the CCD shown (see plot_ccd), the window layout
        # they were made for, and the overlays
        self._ccd_artists = None
        self._signature = None
        self._overlays = []

    def _animated(self):
        if self._ccd_artists is not None:
            for artists in self._ccd_artists.values():
                yield from artists
        yield from self._overlays

    def show_ccd(self, ccd, vmin, vmax):
        if vmin is None or vmax is None:
            vmin, vmax = 0.0, 1.0
        cmap = self.cmap
        if vmin > vmax:
            # the colour table reversed
            vmin, vmax = vmax, vmin
            cmap = cmap[:-2] if cmap.endswith("_r") else cmap + "_r"
        # (a copy, as the images are drawn later, by refresh)
        ccd = ccd.copy()
        signature = (
            ccd.nxtot, ccd.nytot,
            tuple((key, wind.data.shape, wind.extent()) for key, wind in ccd.items()),
        )
        fig = self.figure
        if signature == self._signature:
            plot_ccd(self.ax, ccd, vmin, vmax, cmap, "", "", "", self.animated,
                     self._ccd_artists)
            for key in ccd:
                image = self._ccd_artists[key][0]
                if image.cmap.name != cmap:
                    image.set_cmap(cmap)
        else:
            for artists in (self._ccd_artists or {}).values():
                for artist in artists:
                    artist.remove()
            self._ccd_artists = plot_ccd(self.ax, ccd, vmin, vmax, cmap, "", "", "",
                                         self.animated)
            self._signature = signature
            fig._stale = True
        self.clear_overlays()
        fig._dirty = True

    def draw(self, primitives):
        self._overlays += plot_primitives(self.ax, primitives, self.animated)
        self.figure._dirty = True

    def clear_overlays(self):
        for artist in self._overlays:
            artist.remove()
        self._overlays = []
        self.figure._dirty = True

    def cursor(self, x, y):
        _, x, y, key = self.figure._cursor([self.number], self.number, x, y)
        return (x, y, key)


class MplXYPanel(XYPanel):
    """One panel of a stack sharing the X axis. With 'animated', its series
    and overlays are drawn over the figure's background (see MplFigure)."""

    def __init__(self, figure, ax, spec, xlabel, animated):
        self.figure = figure
        self.ax = ax
        self.animated = animated
        labels = _labels("xy.")
        ax.set_autoscale_on(False)
        ax.tick_params(labelsize=Params["xy.axis.number.fs"])
        ax.set_ylabel(spec.ylabel, **labels)
        if xlabel:
            ax.set_xlabel(xlabel, **labels)
        self.limits = [spec.x1, spec.x2, spec.y1, spec.y2]
        self._series = []
        self._overlays = []
        self._apply_limits()

    def _apply_limits(self, x=True, y=True):
        """Shows the limits set by the program, in X and / or Y. Y limits in
        decreasing order (magnitudes) invert the axis."""
        x1, x2, y1, y2 = self.limits
        # (a zero range would be an error)
        if x1 == x2:
            x1, x2 = 0.0, 1.0
        if y1 == y2:
            y1, y2 = 0.0, 1.0
        if x:
            self.ax.set_xlim(sorted((x1, x2)))
        if y:
            self.ax.set_ylim(y1, y2)
        self.figure._stale = True

    def _animated(self):
        for series in self._series:
            yield from series._animated()
        yield from self._overlays

    def _update(self):
        for series in self._series:
            series._update()

    def series(self, dcol, ecol=None, ms=None):
        series = MplSeries(self, dcol, ecol, Params["lc.symbol.ms"] if ms is None else ms)
        self._series.append(series)
        return series

    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        for n, v in enumerate((x1, x2, y1, y2)):
            if v is not None:
                self.limits[n] = v
        # only the axes given are reset, so that zooming in the other is kept
        self._apply_limits(
            x=x1 is not None or x2 is not None, y=y1 is not None or y2 is not None
        )

    def pan(self, dx):
        # of this panel only (emit=False), as the program pans each panel of
        # a stack itself: the panels sharing its X axis would otherwise
        # shift once for each panel panned
        self.limits[0] += dx
        self.limits[1] += dx
        x1, x2 = self.ax.get_xlim()
        self.ax.set_xlim(x1 + dx, x2 + dx, emit=False)
        self.figure._stale = True

    def draw(self, primitives):
        self._overlays += plot_primitives(self.ax, primitives, self.animated)
        self.figure._dirty = True

    def clear_overlays(self):
        for artist in self._overlays:
            artist.remove()
        self._overlays = []
        self.figure._dirty = True


class MplSeries(Series):
    """Points of one series: a line of markers for each symbol, and the
    error bars as one collection of lines, drawn beneath them.

    Points appended are drawn by themselves, with artists of their own,
    over what is shown already (see MplFigure.refresh), so that an update
    takes the same time however many points there are. The series' own
    artists are given all the points only when they are needed, to draw
    the panel anew."""

    def __init__(self, panel, dcol, ecol, ms):
        from matplotlib.collections import LineCollection

        self.panel = panel
        self.dcol = dcol
        self.ms = ms
        self.data = SeriesData()
        self._lines = {}
        self._errors = None
        if ecol is not None:
            self._errors = LineCollection(
                [], colors=[rgb(ecol)], linewidths=Params["lc.error.lw"],
                animated=panel.animated,
            )
            panel.ax.add_collection(self._errors, autolim=False)
        # whether the artists hold all the points, and how many points are
        # shown
        self._synced = True
        self._ndrawn = 0
        # artists for points appended, and for their error bars
        self._new_lines = {}
        self._new_errors = None
        if ecol is not None:
            self._new_errors = LineCollection(
                [], colors=[rgb(ecol)], linewidths=Params["lc.error.lw"], animated=True
            )
            panel.ax.add_collection(self._new_errors, autolim=False)

    def _animated(self):
        # error bars beneath the points
        if self._errors is not None:
            yield self._errors
        yield from self._lines.values()

    def append(self, t, f, fe, symb):
        self.data.append(t, f, fe, symb)
        self._synced = False

    def set_data(self, t, f, fe, symb):
        self.data.set(t, f, fe, symb)
        self._synced = False
        self.panel.figure._dirty = True

    def trim(self, tmin):
        n = len(self.data)
        self.data.trim(tmin)
        if len(self.data) < n:
            self._synced = False
            self.panel.figure._dirty = True

    def _line(self, lines, symbol, animated):
        if symbol not in lines:
            (lines[symbol],) = self.panel.ax.plot(
                [], [], animated=animated, **marker_style(symbol, self.ms, self.dcol)
            )
        return lines[symbol]

    @staticmethod
    def _set(lines, errors, line, t, f, fe, symb):
        """Gives lines of markers by symbol (made with 'line' as needed) and
        error bars the points (t, f, fe, symb)."""
        # (lines of symbols not among them are emptied)
        for symbol in set(np.unique(symb).tolist()) | set(lines):
            ok = symb == symbol
            line(Symbol(symbol)).set_data(t[ok], f[ok])
        if errors is not None:
            segments = np.empty((len(t), 2, 2))
            segments[:, :, 0] = t[:, None]
            segments[:, 0, 1] = f - fe
            segments[:, 1, 1] = f + fe
            errors.set_segments(segments)

    def _update(self):
        """Gives the series' artists all the points held."""
        if not self._synced:
            self._synced = True
            d = self.data
            self._set(
                self._lines, self._errors,
                lambda s: self._line(self._lines, s, self.panel.animated),
                d.t, d.f, d.fe, d.symb,
            )

    def _draw_new(self):
        """Draws the points appended since the series was last drawn."""
        d, n = self.data, self._ndrawn
        self._set(
            self._new_lines, self._new_errors,
            lambda s: self._line(self._new_lines, s, True),
            d.t[n:], d.f[n:], d.fe[n:], d.symb[n:],
        )
        fig = self.panel.figure.fig
        if self._new_errors is not None:
            fig.draw_artist(self._new_errors)
        for line in self._new_lines.values():
            fig.draw_artist(line)
        self._ndrawn = len(d)


def check_file_type(plotfile):
    """Raises ValueError unless matplotlib can write a file of plotfile's type,
    given by its extension, so that programs can check a file name before
    they start rather than when they write it."""
    from matplotlib.backend_bases import FigureCanvasBase

    from .. import file_type

    types = FigureCanvasBase.get_supported_filetypes()
    if file_type(plotfile) not in types:
        raise ValueError(
            f"the matplotlib plotting backend cannot write '{plotfile}': its"
            f" file types are {', '.join(sorted(types))}"
        )


def open_mpl_figure(title, geometry, plotfile=None, default_size=None):
    """Factory for the 'matplotlib' backend (see hipercam.plotting): a
    pyplot window titled 'title', or a file of any type matplotlib can
    write."""
    if plotfile is not None:
        check_file_type(plotfile)
    return MplFigure(title, geometry, plotfile, default_size)
