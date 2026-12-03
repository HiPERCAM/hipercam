"""
The pyqtgraph drawing code: plot windows, image panels, stacked XY panels
and series, and the rendering of drawing primitives. Used both by the plot
server and in-process.

Everything here is retained-mode: images and overlays are items that are
updated or replaced, not re-drawn from scratch. Look and feel follows
:mod:`hipercam.plotting.style`, converted from PGPLOT units to pixels.
"""

import collections
import os

import numpy as np
import pyqtgraph as pg
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

from ..buffers import SeriesData
from ..cmaps import GREY, to_argb32
from .fastitems import DotsItem, FastImageItem, minmax_decimate
from ..primitives import Arrow, Circle, Markers, Polyline, Text
from ..style import FSCALE, Params, Symbol, rgb

Qt = QtCore.Qt

#: pixels per PGPLOT line-width unit (0.005 inch)
LW_PX = 0.6

#: marker size in pixels per unit of PGPLOT character height
MARKER_PX = 6.0

#: default window size in pixels
DEFAULT_SIZE = (900, 700)

#: how to draw images: 'fast' (FastImageItem) or 'pyqtgraph' (ImageItem)
#: (environment variable HIPERCAM_PLOT_IMAGE)
IMAGE_ITEM = os.environ.get("HIPERCAM_PLOT_IMAGE", "fast").strip().lower()

#: how to draw light curve points: 'dots' or 'lines'
#: (environment variable HIPERCAM_PLOT_LC)
LC_STYLE = os.environ.get("HIPERCAM_PLOT_LC", "dots").strip().lower()

#: maximum number of key presses kept for Device.events
MAX_EVENTS = 100

_PEN_STYLES = {
    1: Qt.PenStyle.SolidLine,
    2: Qt.PenStyle.DashLine,
    3: Qt.PenStyle.DashDotLine,
    4: Qt.PenStyle.DotLine,
    5: Qt.PenStyle.DashDotDotLine,
}


def qcolor(colour):
    r, g, b = rgb(colour)
    return QtGui.QColor.fromRgbF(r, g, b)


def qpen(colour, lw=1, ls=1):
    pen = QtGui.QPen(qcolor(colour))
    pen.setCosmetic(True)
    pen.setWidthF(max(1.0, LW_PX * lw))
    pen.setStyle(_PEN_STYLES.get(int(ls), Qt.PenStyle.SolidLine))
    return pen


def qfont(px, bold=False):
    font = QtGui.QFont()
    font.setPixelSize(max(6, int(round(px))))
    font.setBold(bold)
    return font


def char_px(width, height):
    """Pixel size of a font of PGPLOT character height 1 in a panel of the
    given size (PGPLOT: 1/40 of the panel size)."""
    return FSCALE * min(16.0, max(7.0, 0.85 * min(width, height) / 40))


def symbol_style(code, ch, colour):
    """pyqtgraph symbol options for a PGPLOT marker number."""
    size = max(2.0, MARKER_PX * ch * FSCALE)
    col = qcolor(colour)
    pen = pg.mkPen(col)
    brush = pg.mkBrush(col)
    code = int(code)
    if code == Symbol.DOT:
        return dict(symbol="s", size=2, pen=None, brush=brush)
    if code == Symbol.FILLED_CIRCLE:
        return dict(symbol="o", size=size, pen=pen, brush=brush)
    if code == Symbol.CROSS:
        return dict(symbol="x", size=size, pen=pen, brush=brush)
    if code == Symbol.PLUS:
        return dict(symbol="+", size=size, pen=pen, brush=brush)
    if code == Symbol.OPEN_TRIANGLE:
        return dict(symbol="t1", size=size, pen=pen, brush=None)
    if code == Symbol.CIRCLE:
        return dict(symbol="o", size=size, pen=pen, brush=None)
    if code == Symbol.SQUARE:
        return dict(symbol="s", size=size, pen=pen, brush=None)
    if code == Symbol.STAR:
        return dict(symbol="star", size=size, pen=pen, brush=brush)
    return dict(symbol="o", size=size, pen=pen, brush=brush)


def style_plot(plot, ch, title="", xlabel="", ylabel="", show_x_values=True):
    """Gives a PlotItem the hipercam look: a box of four axes in the axis
    colour with inward ticks, numbers on the left and bottom only."""
    P = Params
    axis_pen = pg.mkPen(qcolor(P["axis.ci"]))
    numbers = qfont(P["axis.number.ch"] * ch)
    label_css = {
        "color": qcolor(P["axis.label.ci"]).name(),
        "font-size": f"{int(round(P['axis.label.ch'] * ch))}px",
    }
    for name in ("left", "bottom", "right", "top"):
        plot.showAxis(name)
        axis = plot.getAxis(name)
        axis.setPen(axis_pen)
        axis.setTextPen(axis_pen)
        # show values as they are (no "x0.001" scaling of the axis)
        axis.enableAutoSIPrefix(False)
        # inward ticks, numbers only at major ticks as PGPLOT does
        axis.setStyle(tickLength=-int(round(0.6 * ch)), tickFont=numbers, maxTextLevel=0)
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


def draw_primitives(plot, prims, ch):
    """Adds primitives to a PlotItem; returns the items created. Lines and
    circles sharing a pen are combined into single path items for speed."""
    items = []
    paths = {}

    def path_for(ci, lw, ls):
        key = (tuple(rgb(ci)), float(lw), int(ls))
        if key not in paths:
            paths[key] = QtGui.QPainterPath()
        return paths[key]

    for p in prims:
        if isinstance(p, Polyline):
            x = np.asarray(p.x, dtype=float)
            y = np.asarray(p.y, dtype=float)
            if len(x) > 1:
                path_for(p.ci, p.lw, p.ls).addPath(pg.arrayToQPath(x, y, connect="all"))

        elif isinstance(p, Circle):
            path_for(p.ci, p.lw, p.ls).addEllipse(QtCore.QPointF(p.x, p.y), p.r, p.r)

        elif isinstance(p, Arrow):
            path = path_for(p.ci, p.lw, 1)
            path.moveTo(p.x1, p.y1)
            path.lineTo(p.x2, p.y2)
            col = qcolor(p.ci)
            head = pg.ArrowItem(
                pos=(p.x2, p.y2),
                angle=arrow_angle(p.x2 - p.x1, p.y2 - p.y1),
                headLen=max(9, 1.3 * ch),
                tipAngle=45,
                tailLen=None,
                pen=pg.mkPen(col),
                brush=pg.mkBrush(col),
            )
            plot.addItem(head)
            items.append(head)

        elif isinstance(p, Markers):
            x = np.atleast_1d(np.asarray(p.x, dtype=float))
            if len(x):
                item = pg.ScatterPlotItem(
                    x=x, y=np.atleast_1d(np.asarray(p.y, dtype=float)),
                    pxMode=True, **symbol_style(p.symbol, p.ch, p.ci),
                )
                plot.addItem(item)
                items.append(item)

        elif isinstance(p, Text):
            item = pg.TextItem(
                p.text, color=qcolor(p.ci), anchor=(p.fjust, 0.8), angle=p.angle
            )
            item.setFont(qfont(p.ch * ch, bold=p.lw >= 3))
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


class ImagePanelView:
    """A panel showing CCD images: one ImageItem per window, created when
    the window layout changes and otherwise just updated."""

    def __init__(self, window, plot, title, limits, ch, lut=None):
        self.window = window
        self.plot = plot
        self.ch = ch
        # colour table, lowest values first (RGB, and ARGB32 for FastImageItem)
        self.lut = GREY if lut is None else np.asarray(lut, dtype=np.uint8)
        self.lut_argb = to_argb32(self.lut)
        # downsampling images to the screen resolution speeds up display; it
        # is not needed (and misbehaves) when exporting hardcopy
        self.downsample = not window.hidden
        style_plot(plot, ch, title, "X", "Y")
        vb = plot.getViewBox()
        vb.setAspectLocked(True)
        self.limits = limits
        xlo, xhi, ylo, yhi = limits
        vb.invertX(xlo > xhi)
        vb.invertY(ylo > yhi)
        self.reset_range()
        self.images = []
        self.static = []
        self.overlays = []
        self.signature = None
        self.inverted = False
        # pan / zoom in one panel applies to all panels of the window
        vb.sigRangeChanged.connect(self._range_changed)

    def _range_changed(self, *args):
        self.window.sync_images(self)

    def reset_range(self):
        xlo, xhi, ylo, yhi = self.limits
        self.plot.getViewBox().setRange(
            xRange=sorted((xlo, xhi)), yRange=sorted((ylo, yhi)), padding=0
        )

    def _build(self, image):
        for item in self.images + self.static:
            if isinstance(item, FreeText):
                item.remove()
            else:
                self.plot.removeItem(item)
        self.images, self.static = [], []
        P = Params
        box_pen = qpen(P["win.box.ci"])
        for wimg in image.windows:
            left, right, bottom, top = wimg.extent
            rect = QtCore.QRectF(left, bottom, right - left, top - bottom)
            if IMAGE_ITEM == "pyqtgraph":
                item = pg.ImageItem(axisOrder="row-major", autoDownsample=self.downsample)
                item.setLookupTable(self.lut[::-1] if self.inverted else self.lut)
                # the position is set after the data (setRect needs the image size)
                item.hc_rect = rect
            else:
                # ('fast-full' draws every pixel; for benchmarking)
                item = FastImageItem(
                    rect, self.downsample and IMAGE_ITEM != "fast-full", self.lut_argb
                )
            self.plot.addItem(item)
            self.images.append(item)

            box = QtWidgets.QGraphicsRectItem(left, bottom, right - left, top - bottom)
            box.setPen(box_pen)
            box.setZValue(5)
            self.plot.addItem(box)
            self.static.append(box)

            if wimg.label:
                self.static.append(
                    FreeText(
                        self.plot, wimg.label, qcolor(P["win.label.ci"]),
                        qfont(P["win.label.ch"] * self.ch), left, bottom, (1.3, 0.8),
                    )
                )

        box = QtWidgets.QGraphicsRectItem(0.5, 0.5, image.nxtot, image.nytot)
        box.setPen(qpen(P["ccd.box.ci"]))
        box.setZValue(5)
        self.plot.addItem(box)
        self.static.append(box)
        self.signature = image.signature()

    def update(self, image, vmin, vmax, clear, prims):
        if image is not None:
            if image.signature() != self.signature:
                self._build(image)
            if vmin is None or vmax is None:
                vmin, vmax = 0.0, 1.0
            if IMAGE_ITEM == "pyqtgraph":
                self._set_imageitems(image, vmin, vmax)
            else:
                for item, wimg in zip(self.images, image.windows):
                    item.set_image(wimg.data, vmin, vmax)
        if clear or image is not None:
            self.clear_overlays()
        if prims:
            self.overlays += draw_primitives(self.plot, prims, self.ch)

    def _set_imageitems(self, image, vmin, vmax):
        """Updates pyqtgraph ImageItems (HIPERCAM_PLOT_IMAGE=pyqtgraph)."""
        inverted = vmin > vmax
        if inverted:
            vmin, vmax = vmax, vmin
        if vmax == vmin:
            vmax = vmin + 1.0
        if inverted != self.inverted:
            self.inverted = inverted
            for item in self.images:
                item.setLookupTable(self.lut[::-1] if inverted else self.lut)
        for item, wimg in zip(self.images, image.windows):
            first = item.image is None
            item.setImage(wimg.data, autoLevels=False, levels=(vmin, vmax))
            if first:
                item.setRect(item.hc_rect)

    def clear_overlays(self):
        for item in self.overlays:
            self.plot.removeItem(item)
        self.overlays = []

    def contains(self, scene_pos):
        return self.plot.getViewBox().sceneBoundingRect().contains(scene_pos)

    def to_data(self, scene_pos):
        """Data coordinates of a scene position."""
        pt = self.plot.getViewBox().mapSceneToView(scene_pos)
        return pt.x(), pt.y()


class SeriesView:
    """Points of one series with optional error bars.

    All points are kept in one buffer. When drawn, only those in the visible
    X range are used, min/max-decimated to the screen resolution. Filled
    circles (nearly all points) are drawn as DotsItem dots, or as a line if
    HIPERCAM_PLOT_LC=lines; other symbols (rare: saturated, non-linear) as
    scatter points; error bars as one multi-segment curve."""

    def __init__(self, panel, dcol, ecol, ch):
        self.panel = panel
        self.dcol = dcol
        self.ch = Params["lc.symbol.ch"] if ch is None else ch
        self.data = SeriesData()
        size = symbol_style(Symbol.FILLED_CIRCLE, self.ch, dcol)["size"]
        if LC_STYLE == "lines":
            self.main = pg.PlotCurveItem(pen=qpen(dcol), skipFiniteCheck=True)
        else:
            self.main = DotsItem(qcolor(dcol), size)
        self.main.setZValue(1)
        panel.plot.addItem(self.main)
        self.others = {}
        self.err_item = None
        if ecol is not None:
            self.err_item = pg.PlotCurveItem(
                connect="pairs", pen=qpen(ecol), skipFiniteCheck=True
            )
            panel.plot.addItem(self.err_item)
        self.dirty = False

    def _scatter(self, code):
        if code not in self.others:
            style = symbol_style(code, self.ch, self.dcol)
            item = pg.ScatterPlotItem(pxMode=True, **style)
            item.setZValue(2)
            self.panel.plot.addItem(item)
            self.others[code] = item
        return self.others[code]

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
        vb = self.panel.plot.getViewBox()
        (x1, x2), _ = vb.viewRange()
        sl = d.visible_slice(x1, x2)
        t, f, fe, symb = d.t[sl], d.f[sl], d.fe[sl], d.symb[sl]
        # buckets: about one per device pixel column
        nbucket = max(100, int(vb.width() * self.panel.window.devicePixelRatioF()))

        if LC_STYLE == "lines":
            tm, fm = t, f
        else:
            main = symb == Symbol.FILLED_CIRCLE
            tm, fm = t[main], f[main]
        tm, fm = minmax_decimate(tm, fm, nbucket)
        if LC_STYLE == "lines":
            self.main.setData(tm, fm, skipFiniteCheck=True)
        else:
            self.main.set_points(tm, fm)

        # other symbols (also emptied if no longer visible)
        for code in set(np.unique(symb).tolist()) | set(self.others):
            if code == Symbol.FILLED_CIRCLE:
                continue
            ok = symb == code
            ts, fs = minmax_decimate(t[ok], f[ok], nbucket)
            self._scatter(int(code)).setData(x=ts, y=fs)

        if self.err_item is not None:
            # no point drawing many more error bars than there are pixels
            if len(t) > 2 * nbucket:
                step = len(t) // nbucket
                t, f, fe = t[::step], f[::step], fe[::step]
            x = np.repeat(t, 2)
            y = np.empty_like(x)
            y[0::2] = f - fe
            y[1::2] = f + fe
            self.err_item.setData(x, y, skipFiniteCheck=True)


class XYPanelView:
    """One panel of a stack sharing the X axis."""

    def __init__(self, window, plot, spec, bottom, xlabel, ch):
        self.window = window
        self.plot = plot
        self.ch = ch
        style_plot(
            plot, ch, "", xlabel if bottom else "", spec["ylabel"], show_x_values=bottom
        )
        plot.getViewBox().setMouseEnabled(x=True, y=True)
        self.limits = [spec["x1"], spec["x2"], spec["y1"], spec["y2"]]
        self.series = []
        self.overlays = []
        self.apply_limits()
        plot.getViewBox().sigXRangeChanged.connect(self._x_changed)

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
        x1, x2, y1, y2 = self.limits
        if x1 == x2:
            x1, x2 = 0.0, 1.0
        if y1 == y2:
            y1, y2 = 0.0, 1.0
        vb = self.plot.getViewBox()
        ranges = {}
        if x:
            ranges["xRange"] = sorted((x1, x2))
        if y:
            vb.invertY(y1 > y2)
            ranges["yRange"] = sorted((y1, y2))
        if ranges:
            vb.setRange(padding=0, **ranges)

    def contains(self, scene_pos):
        return self.plot.getViewBox().sceneBoundingRect().contains(scene_pos)

    def pan(self, dx):
        """Shifts the X range shown (whatever the zoom) and the X limits."""
        self.limits[0] += dx
        self.limits[1] += dx
        (x1, x2), _ = self.plot.getViewBox().viewRange()
        self.plot.getViewBox().setXRange(x1 + dx, x2 + dx, padding=0)

    def draw(self, clear, prims):
        if clear:
            for item in self.overlays:
                self.plot.removeItem(item)
            self.overlays = []
        if prims:
            self.overlays += draw_primitives(self.plot, prims, self.ch)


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
        self.grid = pg.GraphicsLayout()
        self.setCentralItem(self.grid)
        self.image_panels = []
        self.xy_panels = []
        self.series = {}
        # active cursor (see start_cursor), key presses waiting to be
        # collected (see Device.events) and the last mouse position
        self.active_cursor = None
        self.events = collections.deque(maxlen=MAX_EVENTS)
        self._mouse = None
        self._syncing = False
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
        self.setWindowTitle(
            f"hipercam {self.name}: {title}" if title else f"hipercam {self.name}"
        )

    def reset(self):
        """Removes all panels (keeping the window, its size and position)."""
        self.finish_cursor("q")
        self.events.clear()
        self.grid.clear()
        if self._margins is not None:
            self.grid.layout.setContentsMargins(*self._margins)
            self._margins = None
        self.image_panels = []
        self.xy_panels = []
        self.series = {}

    def setup_image_panels(self, titles, nx, ny, limits, lut=None):
        self.reset()
        self.grid_shape = (nx, ny)
        ch = char_px(self.width() / nx, self.height() / ny)
        for n, title in enumerate(titles):
            plot = self.grid.addPlot(row=n // nx, col=n % nx, viewBox=ZoomViewBox())
            self.image_panels.append(ImagePanelView(self, plot, title, limits, ch, lut))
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
            vb = plot.getViewBox()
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
        ch = char_px(self.width(), self.height())
        self.grid.setSpacing(0)
        total = sum(spec["height"] for spec in specs)
        for n, spec in enumerate(specs):
            plot = self.grid.addPlot(row=n, col=0, viewBox=ZoomViewBox())
            plot.getAxis("left").setWidth(int(round(6 * ch)))
            self.grid.layout.setRowStretchFactor(n, max(1, int(round(1000 * spec["height"] / total))))
            panel = XYPanelView(self, plot, spec, n == len(specs) - 1, xlabel, ch)
            self.xy_panels.append(panel)

    def sync_images(self, source):
        """Sets all image panels to the X and Y ranges of one of them (by
        value: pyqtgraph's own view linking aligns views by screen position,
        which is fragile)."""
        if self._syncing:
            return
        self._syncing = True
        try:
            xrange, yrange = source.plot.getViewBox().viewRange()
            for panel in self.image_panels:
                if panel is not source:
                    panel.plot.getViewBox().setRange(
                        xRange=xrange, yRange=yrange, padding=0
                    )
        finally:
            self._syncing = False

    def sync_x(self, source, xrange):
        """Sets all XY panels to the X range of one of them."""
        if self._syncing:
            return
        self._syncing = True
        try:
            for panel in self.xy_panels:
                if panel is not source:
                    panel.plot.getViewBox().setXRange(*xrange, padding=0)
        finally:
            self._syncing = False

    def reset_view(self, scene_pos):
        """Restores the limits set by the program to the panels of the kind
        (image or XY) under a scene position, undoing panning and zooming.
        Returns True if there was a panel there."""
        for panels, contains, reset in (
            (self.image_panels, ImagePanelView.contains, ImagePanelView.reset_range),
            (self.xy_panels, XYPanelView.contains, XYPanelView.apply_limits),
        ):
            if any(contains(panel, scene_pos) for panel in panels):
                for panel in panels:
                    reset(panel)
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
        pen = pg.mkPen(qcolor(2), style=Qt.PenStyle.DashLine)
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
        if QtWidgets.QApplication.platformName() not in ("offscreen", "minimal"):
            self.raise_()
        self.activateWindow()
        self.setFocus()

    def _track(self, scene_pos):
        hit = self.panel_at(scene_pos, self.active_cursor["pids"])
        if hit is not None:
            self.active_cursor["last"] = hit
            for plot, (xline, yline) in self.active_cursor["cross"]:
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

    # events
    def closeEvent(self, event):
        self.closed = True
        self.finish_cursor("q")
        event.accept()

    def keyPressEvent(self, event):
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
                "A" if button == Qt.MouseButton.LeftButton
                else "D" if button == Qt.MouseButton.MiddleButton
                else "X"
            )
            event.accept()
            self.finish_cursor(key)
