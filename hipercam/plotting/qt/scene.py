"""
The pyqtgraph drawing code: plot windows, image panels, stacked XY panels
and series, and the rendering of drawing primitives. Used both by the plot
server and in-process.

Everything here is retained-mode: images and overlays are items that are
updated or replaced, not re-drawn from scratch. Look and feel follows
:mod:`hipercam.plotting.style`, converted from points to pixels. Sizes are
fixed: text, markers and lines keep their size when a window is resized.
"""

import collections

import numpy as np
import pyqtgraph as pg
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from ..buffers import SeriesData
from ..cmaps import GREY, to_argb32
from ..primitives import Arrow, Circle, Markers, Polyline, Text
from ..style import LineStyle, Params, Symbol, rgb
from .app import offscreen_platform
from .fastitems import DotsItem, FastImageItem, stride_slice

Qt = QtCore.Qt

#: z-level of an image panel's images, below everything drawn on them
#: (overlays, cursor lines: z 0; window and CCD outlines: 5; window labels:
#: 10), however the items were added: the images' items are replaced when
#: their shape changes, and Qt puts later items above earlier ones of the
#: same z-level
IMAGE_Z = -1

#: length of the axes' ticks, points
TICK_PT = 4

#: length of an arrow's head, points
ARROW_HEAD_PT = 10

#: default window size in pixels
DEFAULT_SIZE = (900, 700)

#: maximum number of key presses kept for Figure.events
MAX_EVENTS = 100

#: milliseconds to wait after an image panel's view changes (zoom, resize)
#: before telling the program its new scale, so that a zoom by mouse wheel
#: or a window drag is reported once rather than at every step
VIEW_DELAY_MS = 50

#: Qt's pen styles for the style's line styles
_PEN_STYLES = {
    LineStyle.SOLID: Qt.PenStyle.SolidLine,
    LineStyle.DASHED: Qt.PenStyle.DashLine,
    LineStyle.DOT_DASH: Qt.PenStyle.DashDotLine,
    LineStyle.DOTTED: Qt.PenStyle.DotLine,
}


def qcolor(colour):
    r, g, b = rgb(colour)
    return QtGui.QColor.fromRgbF(r, g, b)


def screen_dpi():
    """The screen's logical resolution, pixels per inch: the one Qt uses to
    size fonts given in points, and that window sizes in inches use."""
    screen = QtGui.QGuiApplication.primaryScreen()
    return screen.logicalDotsPerInch() if screen is not None else 96.0


def pt_px(pt):
    """Pixels in a length of 'pt' points, at the screen's logical
    resolution."""
    return pt * screen_dpi() / 72


def qpen(colour, lw=1, ls=LineStyle.SOLID):
    """A pen of width 'lw' points (at least a pixel)."""
    pen = QtGui.QPen(qcolor(colour))
    pen.setCosmetic(True)
    pen.setWidthF(max(1.0, pt_px(lw)))
    pen.setStyle(_PEN_STYLES[ls])
    return pen


def qfont(fs, bold=False):
    """A font of size 'fs' points."""
    font = QtGui.QFont()
    font.setPointSizeF(max(4.0, fs))
    font.setBold(bold)
    return font


#: pyqtgraph's symbols for the style's (and whether they are filled), all
#: but Symbol.DOT (see symbol_style)
_SYMBOLS = {
    Symbol.FILLED_CIRCLE: ("o", True),
    Symbol.CROSS: ("x", True),
    Symbol.PLUS: ("+", True),
    Symbol.OPEN_TRIANGLE: ("t1", False),
    Symbol.CIRCLE: ("o", False),
    Symbol.SQUARE: ("s", False),
    Symbol.STAR: ("star", True),
}


def symbol_style(symbol, ms, colour):
    """pyqtgraph symbol options for a :class:`Symbol`, 'ms' points wide."""
    col = qcolor(colour)
    brush = pg.mkBrush(col)
    if symbol == Symbol.DOT:
        # a single pixel, as in PGPLOT (2 px so that it can be seen)
        return dict(symbol="s", size=2, pen=None, brush=brush)
    pg_symbol, filled = _SYMBOLS[symbol]
    return dict(
        symbol=pg_symbol,
        size=max(2.0, pt_px(ms)),
        pen=pg.mkPen(col),
        brush=brush if filled else None,
    )


def style_plot(plot, prefix, title="", xlabel="", ylabel="", show_x_values=True):
    """Gives a PlotItem the hipercam look: a box of four axes in the axis
    colour with inward ticks, numbers on the left and bottom only. The font
    sizes are the style's '<prefix>axis.label.fs' and '<prefix>axis.number.fs'."""
    P = Params
    axis_pen = pg.mkPen(qcolor(P["axis.col"]))
    numbers = qfont(P[prefix + "axis.number.fs"])
    label_css = {
        "color": qcolor(P["axis.label.col"]).name(),
        "font-size": f"{P[prefix + 'axis.label.fs']:g}pt",
    }
    tick = -int(round(pt_px(TICK_PT)))
    for name in ("left", "bottom", "right", "top"):
        plot.showAxis(name)
        axis = plot.getAxis(name)
        axis.setPen(axis_pen)
        axis.setTextPen(axis_pen)
        # show values as they are (no "x0.001" scaling of the axis)
        axis.enableAutoSIPrefix(False)
        # inward ticks, numbers only at major ticks as PGPLOT does
        axis.setStyle(tickLength=tick, tickFont=numbers, maxTextLevel=0)
        if name in ("right", "top"):
            axis.setStyle(showValues=False)
        else:
            # PGPLOT labels the ends of the axes too
            axis.setStyle(hideOverlappingLabels=False)
    if not show_x_values:
        plot.getAxis("bottom").setStyle(showValues=False)
    if xlabel:
        plot.setLabel("bottom", xlabel, **label_css)
    if ylabel:
        plot.setLabel("left", ylabel, **label_css)
    if title:
        plot.setTitle(title, color=label_css["color"], size=label_css["font-size"])
    plot.hideButtons()
    plot.getViewBox().disableAutoRange()


def arrow_angle(dx, dy):
    """pyqtgraph ArrowItem angle for an arrow pointing along (dx, dy) in a
    view with Y increasing upwards (ArrowItem: 0 = pointing left, rotating
    clockwise on screen)."""
    return float(np.degrees(np.arctan2(dy, -dx)))


def draw_primitives(plot, prims):
    """Adds primitives to a PlotItem; returns the items created. Lines and
    circles sharing a pen are combined into single path items for speed."""
    items = []
    paths = {}

    def path_for(colour, lw, ls):
        key = (tuple(rgb(colour)), float(lw), LineStyle(ls))
        return paths.setdefault(key, QtGui.QPainterPath())

    for p in prims:
        if isinstance(p, Polyline):
            x = np.asarray(p.x, dtype=float)
            y = np.asarray(p.y, dtype=float)
            if len(x) > 1:
                path_for(p.col, p.lw, p.ls).addPath(pg.arrayToQPath(x, y, connect="all"))

        elif isinstance(p, Circle):
            path_for(p.col, p.lw, p.ls).addEllipse(QtCore.QPointF(p.x, p.y), p.r, p.r)

        elif isinstance(p, Arrow):
            path = path_for(p.col, p.lw, LineStyle.SOLID)
            path.moveTo(p.x1, p.y1)
            path.lineTo(p.x2, p.y2)
            col = qcolor(p.col)
            head = pg.ArrowItem(
                pos=(p.x2, p.y2),
                angle=arrow_angle(p.x2 - p.x1, p.y2 - p.y1),
                headLen=pt_px(ARROW_HEAD_PT),
                tipAngle=45,
                tailLen=None,
                pen=pg.mkPen(col),
                brush=pg.mkBrush(col),
            )
            plot.addItem(head)
            items.append(head)

        elif isinstance(p, Markers):
            x = np.array(p.x, dtype=float, ndmin=1)
            if len(x):
                item = pg.ScatterPlotItem(
                    x=x,
                    y=np.array(p.y, dtype=float, ndmin=1),
                    pxMode=True,
                    **symbol_style(p.symbol, p.ms, p.col),
                )
                plot.addItem(item)
                items.append(item)

        elif isinstance(p, Text):
            if p.box:
                fill = qcolor(Params["text.box.col"])
                fill.setAlphaF(Params["text.box.alpha"])
            else:
                fill = None
            item = pg.TextItem(
                p.text, color=qcolor(p.col), anchor=(p.fjust, 0.8), angle=p.angle,
                fill=fill,
            )
            item.setFont(qfont(p.fs, bold=p.bold))
            item.setPos(p.x, p.y)
            plot.addItem(item)
            items.append(item)

        else:
            raise TypeError(f"unrecognised primitive {p!r}")

    for (col, lw, ls), path in paths.items():
        item = QtWidgets.QGraphicsPathItem(path)
        item.setPen(qpen(col, lw, ls))
        plot.addItem(item)
        items.append(item)

    return items


def keep_svg_close_paths():
    """Lets pyqtgraph's SVG exporter read the path data that Qt 6.12 writes.

    The exporter's correctCoordinates (pyqtgraph 0.14) reads a path's data
    as space-separated 'x,y' pairs, each perhaps after a command letter
    ('M0,0 L1,0'), but Qt 6.12 ends closed paths with a separate 'Z', on
    which it fails. This wraps it, once, to take the 'Z's out and put each
    back where it was afterwards: correctCoordinates writes one pair for
    each it reads. Harmless where the exporter has no such problem.
    """
    import importlib

    module = importlib.import_module("pyqtgraph.exporters.SVGExporter")
    correct = module.correctCoordinates
    if getattr(correct, "keeps_close_paths", False):
        return

    def wrapper(node, defs, item, options):
        closed = []
        for path in node.getElementsByTagName("path"):
            tokens = path.getAttribute("d").split()
            where = [n for n, token in enumerate(tokens) if token in ("Z", "z")]
            if where:
                path.setAttribute("d", " ".join(t for t in tokens if t not in ("Z", "z")))
                closed.append((path, where, tokens))
        correct(node, defs, item, options)
        for path, where, tokens in closed:
            new = path.getAttribute("d").split()
            for n in where:
                new.insert(n, tokens[n])
            path.setAttribute("d", " ".join(new))

    wrapper.keeps_close_paths = True
    module.correctCoordinates = wrapper


class FreeText:
    """Text attached to a data position but not clipped to the plot's view
    box, since PGPLOT does not clip text: window labels in particular often
    sit just outside the plotted region.

    It is a plain QGraphicsSimpleTextItem, a child of the PlotItem, moved
    whenever the view changes (pyqtgraph's TextItem re-positions itself while
    painting, which leaves trails outside the view box). It is hidden while
    its data position is outside the visible region, so zooming in does not
    leave labels of windows out of view drawn over the axes.

    'anchor' is as for pyqtgraph's TextItem: the fraction of the text's width
    and height to shift it left and up from the position."""

    def __init__(self, plot, text, colour, font, x, y, anchor=(0.0, 0.0)):
        self.plot = plot
        self.x, self.y = x, y
        self.anchor = anchor
        self.vb = plot.getViewBox()
        self.item = QtWidgets.QGraphicsSimpleTextItem(text, plot)
        self.item.setBrush(QtGui.QBrush(colour))
        self.item.setFont(font)
        self.item.setZValue(10)
        self.vb.sigTransformChanged.connect(self.place)
        self.vb.sigResized.connect(self.place)
        self.place()

    def place(self, *args):
        pos = self.plot.mapFromItem(self.vb.childGroup, QtCore.QPointF(self.x, self.y))
        # visible only while the data position is in view (with a pixel of
        # tolerance for positions on the edge)
        view = self.vb.geometry().adjusted(-1, -1, 1, 1)
        if not view.contains(pos):
            self.item.setVisible(False)
            return
        rect = self.item.boundingRect()
        self.item.setPos(
            pos.x() - self.anchor[0] * rect.width(),
            pos.y() - self.anchor[1] * rect.height(),
        )
        self.item.setVisible(True)

    def remove(self):
        for signal in (self.vb.sigTransformChanged, self.vb.sigResized):
            try:
                signal.disconnect(self.place)
            except (TypeError, RuntimeError):
                pass
        scene = self.item.scene()
        if scene is not None:
            scene.removeItem(self.item)


class PanelView:
    """What image and XY panels share: a PlotItem in a PlotWindow, and
    overlays (items drawn from primitives) that are cleared together."""

    def __init__(self, window, plot):
        self.window = window
        self.plot = plot
        self.vb = plot.getViewBox()
        self.overlays = []

    def contains(self, scene_pos):
        return self.vb.sceneBoundingRect().contains(scene_pos)

    def add_overlays(self, prims):
        if prims:
            self.overlays += draw_primitives(self.plot, prims)

    def clear_overlays(self):
        for item in self.overlays:
            self.plot.removeItem(item)
        self.overlays = []


class ImagePanelView(PanelView):
    """A panel showing CCD images: one image item per CCD window, created
    when the window layout changes and otherwise just updated."""

    def __init__(self, window, plot, title, limits, lut=None):
        super().__init__(window, plot)
        # colour table, lowest values first, as ARGB32 for FastImageItem
        self.lut_argb = to_argb32(GREY if lut is None else np.asarray(lut, dtype=np.uint8))
        # downsampling images to the screen resolution speeds up display; it
        # is not needed (and misbehaves) when exporting hardcopy. On screen,
        # the panel tells the program its scale, so that it can send images
        # already downsampled.
        self.downsample = not window.hidden
        # the scale last reported, and the intensity limits of the image
        # shown (kept for 'resample')
        self.scale = None
        self.vmin, self.vmax = 0.0, 1.0
        style_plot(plot, "", title, "X", "Y")
        self.vb.setAspectLocked(True)
        self.limits = limits
        xlo, xhi, ylo, yhi = limits
        # bool(): limits may be numpy floats, and PyQt rejects numpy bools
        # (in the ViewBox menu's "Invert" check boxes)
        self.vb.invertX(bool(xlo > xhi))
        self.vb.invertY(bool(ylo > yhi))
        self.reset_range()
        # image items, and the boxes and labels around them: all re-made
        # when the CCD window layout (its 'signature') changes
        self.images = []
        self.static = []
        self.signature = None
        # pan / zoom in one panel applies to all panels of the window
        self.vb.sigRangeChanged.connect(lambda *args: self.window.sync_images(self))
        # report the scale once the view has settled after a change
        self._view_timer = QtCore.QTimer(window)
        self._view_timer.setSingleShot(True)
        self._view_timer.timeout.connect(self.report_view)
        for signal in (self.vb.sigRangeChanged, self.vb.sigResized):
            signal.connect(lambda *args: self._view_timer.start(VIEW_DELAY_MS))

    def report_view(self):
        """Tells the program the panel's scale (data units per device pixel)
        if it has changed, so that it can send images sampled to suit."""
        win = self.window
        if not self.downsample or win.closed or self not in win.image_panels:
            return
        ux, uy = self.vb.viewPixelSize()
        dpr = win.devicePixelRatioF()
        scale = (abs(ux) / dpr, abs(uy) / dpr)
        if self.scale is not None and np.allclose(scale, self.scale, rtol=1e-3, atol=0):
            return
        self.scale = scale
        win.report_view(self, *scale)

    def reset_range(self):
        """Shows the limits set by the program."""
        xlo, xhi, ylo, yhi = self.limits
        self.vb.setRange(
            xRange=sorted((xlo, xhi)), yRange=sorted((ylo, yhi)), padding=0
        )

    reset_view = reset_range

    def _build(self, image):
        for item in self.images + self.static:
            if isinstance(item, FreeText):
                item.remove()
            else:
                self.plot.removeItem(item)
        self.images, self.static = [], []
        P = Params
        box_pen = qpen(P["win.box.col"])
        for wimg in image.windows:
            left, right, bottom, top = wimg.extent
            rect = QtCore.QRectF(left, bottom, right - left, top - bottom)
            item = FastImageItem(rect, self.downsample, self.lut_argb)
            item.setZValue(IMAGE_Z)
            self.plot.addItem(item)
            self.images.append(item)

            box = QtWidgets.QGraphicsRectItem(left, bottom, right - left, top - bottom)
            box.setPen(box_pen)
            box.setZValue(5)
            self.plot.addItem(box)
            self.static.append(box)

            if wimg.label:
                # label just below and left of the window's lower-left corner
                self.static.append(
                    FreeText(
                        self.plot,
                        wimg.label,
                        qcolor(P["win.label.col"]),
                        qfont(P["win.label.fs"]),
                        left,
                        bottom,
                        (1.3, 0.8),
                    )
                )

        # outline of the whole CCD (pixel centres at integers from 1)
        box = QtWidgets.QGraphicsRectItem(0.5, 0.5, image.nxtot, image.nytot)
        box.setPen(qpen(P["ccd.box.col"]))
        box.setZValue(5)
        self.plot.addItem(box)
        self.static.append(box)
        self.signature = image.signature()

    def update(self, image, vmin, vmax, clear, prims):
        if image is not None:
            if vmin is None or vmax is None:
                vmin, vmax = 0.0, 1.0
            self.vmin, self.vmax = vmin, vmax
            self._show(image)
        # a new image always wipes the overlays drawn on the last one
        if clear or image is not None:
            self.clear_overlays()
        self.add_overlays(prims)

    def resample(self, image):
        """Replaces the image shown by the same one sampled differently,
        keeping the overlays and intensity limits."""
        self._show(image)

    def _show(self, image):
        # (images sampled differently have different shapes, and so new
        # items: their size and position are set from the data)
        if image.signature() != self.signature:
            self._build(image)
        for item, wimg in zip(self.images, image.windows):
            item.set_image(wimg.data, self.vmin, self.vmax)

    def to_data(self, scene_pos):
        """Data coordinates of a scene position."""
        pt = self.vb.mapSceneToView(scene_pos)
        return pt.x(), pt.y()


class SeriesView:
    """Points of one series with optional error bars.

    All points are kept in one buffer. When drawn, only those in the visible
    X range are used, stride sampled to at most POINTS_PER_PIXEL per device
    pixel column (see stride_slice). Filled circles (nearly all points) are
    drawn as DotsItem dots; other symbols
    (rare: saturated, non-linear) as scatter points, all of them unless
    there are more than the sampled points; error bars (of the sampled
    points) as one multi-segment curve."""

    POINTS_PER_PIXEL = 4

    def __init__(self, panel, dcol, ecol, ms):
        self.panel = panel
        self.dcol = dcol
        self.ms = Params["lc.symbol.ms"] if ms is None else ms
        self.data = SeriesData()
        size = symbol_style(Symbol.FILLED_CIRCLE, self.ms, dcol)["size"]
        self.main = DotsItem(qcolor(dcol), size)
        self.main.setZValue(1)
        panel.plot.addItem(self.main)
        self.others = {}
        self.err_item = None
        if ecol is not None:
            self.err_item = pg.PlotCurveItem(
                connect="pairs", pen=qpen(ecol, Params["lc.error.lw"]), skipFiniteCheck=True
            )
            panel.plot.addItem(self.err_item)
        self.dirty = False

    def _scatter(self, symbol):
        if symbol not in self.others:
            style = symbol_style(symbol, self.ms, self.dcol)
            item = pg.ScatterPlotItem(pxMode=True, **style)
            item.setZValue(2)
            self.panel.plot.addItem(item)
            self.others[symbol] = item
        return self.others[symbol]

    def append(self, t, f, fe, symb):
        self.data.append(t, f, fe, symb)
        self.dirty = True

    def set_data(self, t, f, fe, symb):
        self.data.set(t, f, fe, symb)
        self.dirty = True

    def trim(self, tmin):
        self.data.trim(tmin)
        self.dirty = True

    def flush(self):
        if self.dirty:
            self.redraw()
            self.dirty = False

    def redraw(self):
        """Draws the visible points (also called when the X range changes)."""
        d = self.data
        vb = self.panel.vb
        (x1, x2), _ = vb.viewRange()
        sl = d.visible_slice(x1, x2)
        t, f, fe, symb = d.t[sl], d.f[sl], d.fe[sl], d.symb[sl]
        ncol = max(100, int(vb.width() * self.panel.window.devicePixelRatioF()))

        # sample of the points, anchored on their absolute index
        nmax = self.POINTS_PER_PIXEL * ncol
        sub = stride_slice(len(t), d.ntrimmed + sl.start, nmax)
        ts, fs, fes, ss = t[sub], f[sub], fe[sub], symb[sub]

        main = ss == Symbol.FILLED_CIRCLE
        self.main.set_points(ts[main], fs[main])

        # other symbols (also emptied if no longer visible)
        for symbol in set(np.unique(symb).tolist()) | set(self.others):
            if symbol != Symbol.FILLED_CIRCLE:
                ok = symb == symbol
                if ok.sum() <= nmax:
                    self._scatter(Symbol(symbol)).setData(x=t[ok], y=f[ok])
                else:
                    ok = ss == symbol
                    self._scatter(Symbol(symbol)).setData(x=ts[ok], y=fs[ok])

        if self.err_item is not None:
            # pairs of points (t, f - fe), (t, f + fe), drawn connect="pairs"
            x = np.repeat(ts, 2)
            y = np.empty_like(x)
            y[0::2] = fs - fes
            y[1::2] = fs + fes
            self.err_item.setData(x, y, skipFiniteCheck=True)


class XYPanelView(PanelView):
    """One panel of a stack sharing the X axis. 'bottom': whether it is the
    bottom panel, the only one with X axis numbers and label."""

    def __init__(self, window, plot, spec, bottom, xlabel):
        super().__init__(window, plot)
        style_plot(
            plot, "xy.", "", xlabel if bottom else "", spec["ylabel"], show_x_values=bottom
        )
        self.vb.setMouseEnabled(x=True, y=True)
        self.limits = [spec["x1"], spec["x2"], spec["y1"], spec["y2"]]
        self.series = []
        self.apply_limits()
        self.vb.sigXRangeChanged.connect(self._x_changed)

    def _x_changed(self, vb, xrange):
        for series in self.series:
            series.redraw()
        # keep the other panels of the stack in step (pyqtgraph's own
        # linking aligns views by screen position, which is fragile)
        self.window.sync_x(self, xrange)

    def set_limits(self, x1, x2, y1, y2):
        for n, v in enumerate((x1, x2, y1, y2)):
            if v is not None:
                self.limits[n] = v
        # only the axes given are reset, so that zooming in the other is kept
        self.apply_limits(
            x=x1 is not None or x2 is not None, y=y1 is not None or y2 is not None
        )

    def apply_limits(self, x=True, y=True):
        """Shows the limits set by the program, in X and / or Y. Y limits in
        decreasing order (magnitudes) invert the axis."""
        x1, x2, y1, y2 = self.limits
        # (a zero range would be an error)
        if x1 == x2:
            x1, x2 = 0.0, 1.0
        if y1 == y2:
            y1, y2 = 0.0, 1.0
        ranges = {}
        if x:
            ranges["xRange"] = sorted((x1, x2))
        if y:
            self.vb.invertY(bool(y1 > y2))
            ranges["yRange"] = sorted((y1, y2))
        if ranges:
            self.vb.setRange(padding=0, **ranges)

    reset_view = apply_limits

    def pan(self, dx):
        """Shifts the X range shown (whatever the zoom) and the X limits, of
        this panel only: the program pans each panel of a stack itself, so
        the other panels following this one would shift them once for each
        panel panned."""
        self.limits[0] += dx
        self.limits[1] += dx
        (x1, x2), _ = self.vb.viewRange()
        win = self.window
        syncing, win._syncing = win._syncing, True
        try:
            self.vb.setXRange(x1 + dx, x2 + dx, padding=0)
        finally:
            win._syncing = syncing

    def draw(self, clear, prims):
        if clear:
            self.clear_overlays()
        self.add_overlays(prims)


class ZoomViewBox(pg.ViewBox):
    """A ViewBox in which a left-button drag with Shift held draws a rectangle
    and zooms to it when the button is released; other drags pan or zoom as
    usual."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._rect_drag = False

    def mouseDragEvent(self, ev, axis=None):
        if ev.isStart():
            self._rect_drag = (
                axis is None
                and ev.button() == Qt.MouseButton.LeftButton
                and bool(ev.modifiers() & Qt.KeyboardModifier.ShiftModifier)
            )
        if not self._rect_drag:
            super().mouseDragEvent(ev, axis)
            return
        # pyqtgraph draws and zooms to a rectangle in RectMode: switch to it
        # for the length of this drag only
        mode = self.state["mouseMode"]
        self.state["mouseMode"] = pg.ViewBox.RectMode
        try:
            super().mouseDragEvent(ev, axis)
        finally:
            self.state["mouseMode"] = mode

    def showAxRect(self, ax, **kwargs):
        # no padding around the rectangle, as for all ranges set here
        kwargs.setdefault("padding", 0)
        super().showAxRect(ax, **kwargs)


class PlotWindow(pg.GraphicsView):
    """A top-level plot window holding either a grid of image panels or a
    stack of XY panels. Closing it (close button or Cmd/Ctrl+W) only hides it
    (marked 'closed'). In any panel, Shift+drag zooms to a rectangle and a
    double-click restores the program's limits."""

    def __init__(self, name, title, use_gl, hidden):
        super().__init__(useOpenGL=use_gl)
        self.name = name
        self.hidden = hidden
        self.closed = False
        self.owner = None
        # called with messages for the owner that are not replies (set by
        # the Dispatcher)
        self.notify = None
        self.grid = pg.GraphicsLayout()
        self.setCentralItem(self.grid)
        # the layout's own spacing, which setup_xy_panels changes
        layout = self.grid.layout
        self._spacing = (layout.horizontalSpacing(), layout.verticalSpacing())
        self.image_panels = []
        self.xy_panels = []
        self.series = {}
        # active cursor (see start_cursor), key presses waiting to be
        # collected (see Figure.events) and the last mouse position
        self.active_cursor = None
        self.events = collections.deque(maxlen=MAX_EVENTS)
        self._mouse = None
        # set while panels are being brought into line with one of them, so
        # that the range changes this causes do not start more syncing
        self._syncing = False
        # the layout's own margins, before fit_image_panels changed them
        self._margins = None
        # deferred re-fitting of image panels; owned by the window so it
        # cannot fire after the window has gone
        self._fit_timer = QtCore.QTimer(self)
        self._fit_timer.setSingleShot(True)
        self._fit_timer.timeout.connect(self.fit_image_panels)
        self.set_title(title)
        if hidden:
            self.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen, True)
        self.scene().sigMouseMoved.connect(self._mouse_moved)
        self.scene().sigMouseClicked.connect(self._mouse_clicked)
        # Ctrl+W (Cmd+W on macOS, where Qt maps Ctrl to Cmd) closes the
        # window, as its close button does
        QtGui.QShortcut(QtGui.QKeySequence("Ctrl+W"), self, self.close)

    def set_title(self, title):
        self.setWindowTitle(title or self.name)

    def reset(self):
        """Removes all panels (keeping the window, its size and position)."""
        self.finish_cursor("q")
        self.events.clear()
        # undo what setting up the panels changed in the layout, so that a
        # window re-used for another kind of panel lays them out as a new
        # one does: the spacing (the panels' size limits go with them, and
        # the rows' stretch factors with the rows)
        self.grid.clear()
        layout = self.grid.layout
        layout.setHorizontalSpacing(self._spacing[0])
        layout.setVerticalSpacing(self._spacing[1])
        if self._margins is not None:
            layout.setContentsMargins(*self._margins)
            self._margins = None
        self.image_panels = []
        self.xy_panels = []
        self.series = {}

    def setup_image_panels(self, titles, nx, ny, limits, lut=None):
        self.reset()
        self.grid_shape = (nx, ny)
        for n, title in enumerate(titles):
            plot = self.grid.addPlot(row=n // nx, col=n % nx, viewBox=ZoomViewBox())
            self.image_panels.append(ImagePanelView(self, plot, title, limits, lut))
        self._fit_timer.start(0)

    def fit_image_panels(self):
        """Sizes each image panel so that its X and Y limits are shown at the
        same scale and fill the plot box, centred in its cell, as PGPLOT's
        pgenv does (pyqtgraph would otherwise widen one of the ranges)."""
        if self.closed or not self.image_panels:
            return
        nx, ny = self.grid_shape
        layout = self.grid.layout
        # available space from the window, not the layout (which grows to
        # fit its contents)
        if self._margins is None:
            self._margins = layout.getContentsMargins()
        left, top, right, bottom = self._margins
        hs = max(0.0, layout.horizontalSpacing())
        vs = max(0.0, layout.verticalSpacing())
        size = self.viewport().size()
        cell_w = (size.width() - left - right - hs * (nx - 1)) / nx - 1
        cell_h = (size.height() - top - bottom - vs * (ny - 1)) / ny - 1
        width = height = 0.0
        for panel in self.image_panels:
            plot = panel.plot
            vb = panel.vb
            # space taken by axes and title
            ex = plot.width() - vb.width()
            ey = plot.height() - vb.height()
            xlo, xhi, ylo, yhi = panel.limits
            dx, dy = abs(xhi - xlo), abs(yhi - ylo)
            if dx == 0 or dy == 0:
                continue
            scale = min((cell_w - ex) / dx, (cell_h - ey) / dy)
            if scale <= 0:
                continue
            size = QtCore.QSizeF(scale * dx + ex, scale * dy + ey)
            plot.setMinimumSize(size)
            plot.setMaximumSize(size)
            layout.setAlignment(plot, Qt.AlignmentFlag.AlignCenter)
            panel.reset_range()
            width = max(width, size.width())
            height = max(height, size.height())

        # centre the grid of panels in the window
        if width > 0:
            xpad = max(0.0, (nx * cell_w - nx * width) / 2)
            ypad = max(0.0, (ny * cell_h - ny * height) / 2)
            layout.setContentsMargins(left + xpad, top + ypad, right + xpad, bottom + ypad)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        # (also called from the base class constructor)
        if getattr(self, "image_panels", None):
            self._fit_timer.start(0)

    def setup_xy_panels(self, specs, xlabel):
        self.reset()
        # room for the Y numbers and label
        P = Params
        fs = max(P["xy.axis.number.fs"], P["xy.axis.label.fs"])
        axis_width = int(round(5 * pt_px(fs)))
        self.grid.setSpacing(0)
        total = sum(spec["height"] for spec in specs)
        for n, spec in enumerate(specs):
            plot = self.grid.addPlot(row=n, col=0, viewBox=ZoomViewBox())
            # the same width for all, so that the X axes line up
            plot.getAxis("left").setWidth(axis_width)
            # heights in proportion to spec["height"] (stretch factors are int)
            stretch = max(1, int(round(1000 * spec["height"] / total)))
            self.grid.layout.setRowStretchFactor(n, stretch)
            panel = XYPanelView(self, plot, spec, n == len(specs) - 1, xlabel)
            self.xy_panels.append(panel)

    def _sync(self, panels, source, set_range):
        """Calls set_range(vb) on the view boxes of all 'panels' but 'source'.
        Done by value: pyqtgraph's own view linking aligns views by screen
        position, which is fragile."""
        if self._syncing:
            return
        self._syncing = True
        try:
            for panel in panels:
                if panel is not source:
                    set_range(panel.vb)
        finally:
            self._syncing = False

    def report_view(self, panel, ux, uy):
        """Tells the owner the scale of an image panel (see protocol.py)."""
        if self.notify is not None and self.owner is not None:
            self.notify(("view", self.owner, self.image_panels.index(panel), ux, uy))

    def sync_images(self, source):
        """Sets all image panels to the X and Y ranges of one of them."""
        xrange, yrange = source.vb.viewRange()
        self._sync(
            self.image_panels,
            source,
            lambda vb: vb.setRange(xRange=xrange, yRange=yrange, padding=0),
        )

    def sync_x(self, source, xrange):
        """Sets all XY panels to the X range of one of them."""
        self._sync(self.xy_panels, source, lambda vb: vb.setXRange(*xrange, padding=0))

    def reset_view(self, scene_pos):
        """Restores the limits set by the program to the panels of the kind
        (image or XY) under a scene position, undoing panning and zooming.
        Returns True if there was a panel there."""
        for panels in (self.image_panels, self.xy_panels):
            if any(panel.contains(scene_pos) for panel in panels):
                for panel in panels:
                    panel.reset_view()
                return True
        return False

    def flush(self):
        for series in self.series.values():
            series.flush()

    def export(self, path):
        import pyqtgraph.exporters as exporters

        app = QtWidgets.QApplication.instance()
        app.processEvents()
        if self.image_panels:
            # twice: the axis sizes settle after the first fit
            for _ in range(2):
                self.fit_image_panels()
                app.processEvents()

        if path.lower().endswith(".svg"):
            keep_svg_close_paths()
            exporter = exporters.SVGExporter(self.scene())
        else:
            exporter = exporters.ImageExporter(self.scene())
            exporter.parameters()["width"] = self.width()
        exporter.export(path)

    # cursor
    def panel_at(self, scene_pos, pids=None):
        """(pid, x, y) of the image panel (restricted to 'pids' if given)
        under a scene position, or None."""
        if scene_pos is None:
            return None
        for pid, panel in enumerate(self.image_panels):
            if (pids is None or pid in pids) and panel.contains(scene_pos):
                return (pid,) + panel.to_data(scene_pos)
        return None

    def start_cursor(self, pid, x, y, anywhere, callback):
        """Waits for a key press or mouse click over image panel 'pid' (or
        over any image panel if 'anywhere'), showing a cross-hair starting at
        (x, y). Calls 'callback' with ("cursor", x, y, key, pid)."""
        self.finish_cursor("q")
        pids = list(range(len(self.image_panels))) if anywhere else [pid]
        # dashed red cross-hair in each panel
        pen = pg.mkPen(qcolor("red"), style=Qt.PenStyle.DashLine)
        cross = []
        for n in pids:
            lines = (
                pg.InfiniteLine(pos=x, angle=90, pen=pen, movable=False),
                pg.InfiniteLine(pos=y, angle=0, pen=pen, movable=False),
            )
            for line in lines:
                self.image_panels[n].plot.addItem(line, ignoreBounds=True)
            cross.append((self.image_panels[n].plot, lines))
        self.active_cursor = dict(callback=callback, pids=pids, cross=cross, last=(pid, x, y))
        if not offscreen_platform():
            self.raise_()
        self.activateWindow()
        self.setFocus()

    def _track(self, scene_pos):
        hit = self.panel_at(scene_pos, self.active_cursor["pids"])
        if hit is not None:
            self.active_cursor["last"] = hit
            for _, (xline, yline) in self.active_cursor["cross"]:
                xline.setPos(hit[1])
                yline.setPos(hit[2])

    def finish_cursor(self, key):
        """Ends the cursor (if any), reporting 'key' at the last position."""
        state, self.active_cursor = self.active_cursor, None
        if state is None:
            return
        for plot, lines in state["cross"]:
            for line in lines:
                plot.removeItem(line)
        pid, x, y = state["last"]
        state["callback"](("cursor", x, y, key, pid))

    def take_events(self):
        """Returns and forgets the key presses made over image panels while
        no cursor was active, as (pid, x, y, key)."""
        events = list(self.events)
        self.events.clear()
        return events

    def window_geometry(self):
        """(width, height, xpos, ypos): the size in inches and the position
        of the window's contents in screen pixels, read as matplotlib's
        windows read theirs (Qt's geometry()), so that stored
        positions suit either."""
        rect = self.geometry()
        dpi = screen_dpi()
        return (rect.width() / dpi, rect.height() / dpi, rect.x(), rect.y())

    def set_window_geometry(self, width, height, xpos=None, ypos=None):
        """Sets the size, in inches, and the position, in screen pixels
        (None to leave it to the window manager), as window_geometry reads
        them."""
        dpi = screen_dpi()
        w, h = int(round(width * dpi)), int(round(height * dpi))
        if xpos is None or ypos is None:
            self.resize(w, h)
        else:
            self.setGeometry(int(xpos), int(ypos), w, h)

    # events
    def closeEvent(self, event):
        self.closed = True
        self.finish_cursor("q")
        # tell the program drawing here that the user has closed the window,
        # and where it was, for window memory
        if self.notify is not None and self.owner is not None:
            self.notify(("closed", self.owner, self.window_geometry()))
        event.accept()

    def keyPressEvent(self, event):
        # a key ends an active cursor; otherwise printable keys pressed over
        # an image panel are saved for Figure.events
        text = event.text()
        if self.active_cursor is not None and text:
            self.finish_cursor(text)
            event.accept()
            return
        if text and text.isprintable():
            hit = self.panel_at(self._mouse)
            if hit is not None:
                self.events.append(hit + (text,))
        super().keyPressEvent(event)

    def _mouse_moved(self, pos):
        self._mouse = pos
        if self.active_cursor is not None:
            self._track(pos)

    def _mouse_clicked(self, event):
        if self.active_cursor is None:
            if event.double() and event.button() == Qt.MouseButton.LeftButton:
                if self.reset_view(event.scenePos()):
                    event.accept()
            return
        pos = event.scenePos()
        if self.panel_at(pos, self.active_cursor["pids"]) is not None:
            self._track(pos)
            button = event.button()
            key = (
                "left" if button == Qt.MouseButton.LeftButton
                else "middle" if button == Qt.MouseButton.MiddleButton
                else "right"
            )
            event.accept()
            self.finish_cursor(key)
