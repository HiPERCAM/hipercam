"""
Probes: what a figure has drawn, summarised the same way for each backend,
so that the shared backend tests can check that the backends agree.

A summary is a dict with a list of 'image' panels and a list of 'xy' panels,
each a dict of:

    title, xlabel, ylabel   the panel's labels
    limits                  (x1, x2, y1, y2) shown; reversed limits are kept
                            in their order, as given
    windows                 extents (left, right, bottom, top) of the CCD
                            windows' images, sorted (image panels)
    series                  the number of points held by each series (XY)
    texts                   every text drawn, sorted (window labels too)
    points                  the number of points shown, i.e. within the
                            limits: markers, and in XY panels the series'
                            points
    outline                 (xmin, xmax, ymin, ymax) of all lines, circles,
                            arrows and boxes drawn, or None

Lines and circles are compared through their extent rather than one by one,
since Qt merges those of the same style into one path.

PGPLOT is probed through FakePgplot, a stand-in for trm.pgplot that keeps
the state of each device as PGPLOT does and records what is drawn in each
panel. The real trm.pgplot cannot open a window or write a file everywhere
the tests run. Qt and matplotlib are probed through the items and artists
they draw.
"""

import math


def union(box, xmin, xmax, ymin, ymax):
    """The extent covering 'box' (None for none) and another."""
    if box is None:
        return (xmin, xmax, ymin, ymax)
    return (min(box[0], xmin), max(box[1], xmax), min(box[2], ymin), max(box[3], ymax))


def count_within(x, y, limits):
    """The number of points (x, y) within limits (x1, x2, y1, y2), in
    either order. Points on a limit count as within it, to a relative 1e-5
    of the range (PGPLOT is given single precision)."""
    import numpy as np

    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)

    def within(v, v1, v2):
        lo, hi = min(v1, v2), max(v1, v2)
        tol = 1e-5 * (hi - lo)
        return (v >= lo - tol) & (v <= hi + tol)

    x1, x2, y1, y2 = limits
    return int((within(x, x1, x2) & within(y, y1, y2)).sum())


def assert_same(a, b, path="summary"):
    """Asserts that two summaries agree, floats to a relative 1e-5 (PGPLOT
    is given single precision)."""
    if isinstance(a, dict) and isinstance(b, dict):
        assert sorted(a) == sorted(b), path
        for key in a:
            assert_same(a[key], b[key], f"{path}[{key!r}]")
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        assert len(a) == len(b), f"{path}: {a} != {b}"
        for n, (x, y) in enumerate(zip(a, b)):
            assert_same(x, y, f"{path}[{n}]")
    elif isinstance(a, float) or isinstance(b, float):
        assert math.isclose(a, b, rel_tol=1e-5, abs_tol=1e-6), f"{path}: {a} != {b}"
    else:
        assert a == b, f"{path}: {a!r} != {b!r}"


# PGPLOT


class FakeRecord:
    """What has been drawn in one panel of a fake PGPLOT device."""

    def __init__(self):
        self.labels = ("", "", "")
        self.window = None
        self.images = []
        self.texts = []
        self.points = 0
        self.outline = None


class FakeDevice:
    """A fake PGPLOT device: trm.pgplot's PGdevice, and the state PGPLOT
    keeps for it."""

    def __init__(self, fake, spec):
        self.fake = fake
        self.spec = spec
        self.grid = (1, 1)
        self.panel = -1
        self.viewport = (0.0, 1.0, 0.0, 1.0)
        self.window = (0.0, 1.0, 0.0, 1.0)
        self.records = {}
        self.key = None
        self.closed = False
        self.select()

    def select(self):
        self.fake.device = self

    def close(self):
        self.closed = True

    def record(self):
        """The record of the panel being drawn in."""
        return self.records.setdefault(self.key, FakeRecord())

    def clear(self, key):
        self.records.pop(key, None)

    def paint_over(self, key):
        """Forgets what has been drawn inside a panel, keeping its labels
        and window, which lie outside what an image covers."""
        old = self.records.pop(key, None)
        if old is not None:
            rec = self.records[key] = FakeRecord()
            rec.labels, rec.window = old.labels, old.window


class FakePgplot:
    """A stand-in for trm.pgplot, for the calls hipercam's PGPLOT backend
    makes. Image panels (pgsubp, pgenv, pgpanl) are recorded under
    ('image', n), the panels numbered across then down; XY panels under
    ('xy', viewport), as each sets its own viewport (pgsvp). pgeras forgets
    everything drawn on the device.

    'cursor' is what pgcurs returns: (x, y, key)."""

    #: viewport of an image panel within its part of the view surface
    PANEL_VIEWPORT = (0.15, 0.85, 0.1, 0.9)

    #: PGPLOT's standard viewport (pgvstd)
    STANDARD_VIEWPORT = (0.1, 0.9, 0.1, 0.9)

    def __init__(self):
        self.device = None
        self.cursor = (0.0, 0.0, "q")

    def PGdevice(self, spec):
        return FakeDevice(self, spec)

    # settings that change nothing recorded

    def pgpap(self, width, aspect):
        pass

    def pgscr(self, ci, r, g, b):
        pass

    def pgsci(self, ci):
        pass

    def pgsch(self, ch):
        pass

    def pgslw(self, lw):
        pass

    def pgsls(self, ls):
        pass

    def pgsfs(self, fs):
        pass

    def pgbbuf(self):
        pass

    def pgebuf(self):
        pass

    def pgbox(self, *args):
        pass

    # panels, viewports and windows

    def pgsubp(self, nx, ny):
        dev = self.device
        dev.grid = (nx, ny)
        dev.panel = -1

    def pgenv(self, x1, x2, y1, y2, just, axis):
        # the next panel, cleared, with standard axes
        dev = self.device
        nx, ny = dev.grid
        dev.panel = (dev.panel + 1) % (nx * ny)
        dev.key = ("image", dev.panel)
        dev.clear(dev.key)
        dev.viewport = self.PANEL_VIEWPORT
        dev.window = (x1, x2, y1, y2)
        dev.record().window = dev.window

    def pgpanl(self, ix, iy):
        dev = self.device
        dev.panel = (iy - 1) * dev.grid[0] + (ix - 1)
        dev.key = ("image", dev.panel)
        dev.viewport = self.PANEL_VIEWPORT

    def pgvstd(self):
        self.device.viewport = self.STANDARD_VIEWPORT

    def pgsvp(self, x1, x2, y1, y2):
        dev = self.device
        dev.viewport = (x1, x2, y1, y2)
        dev.key = ("xy", dev.viewport)

    def pgswin(self, x1, x2, y1, y2):
        dev = self.device
        dev.window = (x1, x2, y1, y2)
        dev.record().window = dev.window

    def pgqvp(self, units=0):
        return self.device.viewport

    def pgeras(self):
        self.device.records.clear()

    # drawing

    def pglab(self, xlabel, ylabel, title):
        self.device.record().labels = (xlabel, ylabel, title)

    def pggray(self, data, fg, bg, tr):
        ny, nx = data.shape
        left, bottom = tr[0] - tr[1] / 2, tr[3] - tr[5] / 2
        self.device.record().images.append(
            (left, left + nx * tr[1], bottom, bottom + ny * tr[5])
        )

    def pgrect(self, x1, x2, y1, y2):
        rec = self.device.record()
        rec.outline = union(rec.outline, min(x1, x2), max(x1, x2), min(y1, y2), max(y1, y2))

    def pgline(self, x, y):
        rec = self.device.record()
        rec.outline = union(rec.outline, min(x), max(x), min(y), max(y))

    def pgcirc(self, x, y, r):
        rec = self.device.record()
        rec.outline = union(rec.outline, x - r, x + r, y - r, y + r)

    def pgarro(self, x1, y1, x2, y2):
        rec = self.device.record()
        rec.outline = union(rec.outline, min(x1, x2), max(x1, x2), min(y1, y2), max(y1, y2))

    def pgpt(self, x, y, symbol):
        # points outside the window are clipped
        dev = self.device
        dev.record().points += count_within(x, y, dev.window)

    def pgerry(self, x, y1, y2, t):
        pass

    def pgptxt(self, x, y, angle, fjust, text):
        self.device.record().texts.append(text)

    def pgcurs(self, x, y):
        return self.cursor


def _float(v):
    return None if v is None else tuple(float(x) for x in v)


def pgplot_summary(fig):
    """Summary of a PGPLOT figure drawn through a FakePgplot."""
    dev = fig._dev
    image = []
    for n, panel in enumerate(fig._imgpanels):
        rec = dev.records.get(("image", n), FakeRecord())
        xlabel, ylabel, title = rec.labels
        image.append(dict(
            title=title, xlabel=xlabel, ylabel=ylabel, limits=_float(rec.window),
            windows=sorted(_float(w) for w in rec.images), texts=sorted(rec.texts),
            points=rec.points, outline=_float(rec.outline),
        ))
    xy = []
    for panel in fig._xypanels:
        viewport = (panel.xv1, panel.xv2, panel.yv1, panel.yv2)
        rec = dev.records.get(("xy", viewport), FakeRecord())
        xlabel, ylabel, title = rec.labels
        xy.append(dict(
            title=title, xlabel=xlabel, ylabel=ylabel, limits=_float(rec.window),
            series=[len(s._data) for s in panel._series], texts=sorted(rec.texts),
            points=rec.points, outline=_float(rec.outline),
        ))
    return dict(image=image, xy=xy)


def install_fake_pgplot(monkeypatch):
    """Makes the PGPLOT backend draw through a new FakePgplot, which it
    returns. A new image paints over everything drawn inside its panel
    before, so the panel's record starts again with each image."""
    import hipercam.plotting.backends.pgplot_ as pgb

    fake = FakePgplot()
    monkeypatch.setattr(pgb, "pg", fake)
    show_ccd = pgb.PgplotImagePanel.show_ccd

    def show(panel, ccd, vmin, vmax):
        nx = panel.figure._grid[0]
        panel.figure._dev.paint_over(("image", (panel.iy - 1) * nx + panel.ix - 1))
        show_ccd(panel, ccd, vmin, vmax)

    monkeypatch.setattr(pgb.PgplotImagePanel, "show_ccd", show)
    return fake


# Qt


def qt_window(fig):
    """The window an in-process Qt figure draws in."""
    fig.transport.sync()
    return fig.transport.dispatcher.owners[fig.token]


def _qt_limits(vb):
    (x1, x2), (y1, y2) = vb.viewRange()
    if vb.state["xInverted"]:
        x1, x2 = x2, x1
    if vb.state["yInverted"]:
        y1, y2 = y2, y1
    return (float(x1), float(x2), float(y1), float(y2))


def _qt_labels(plot):
    return (
        plot.titleLabel.text,
        plot.getAxis("bottom").labelText,
        plot.getAxis("left").labelText,
    )


def _qt_drawn(items, limits):
    """The texts, points (within limits) and outline of Qt items drawn from
    primitives (and of the boxes and labels around CCD windows)."""
    import pyqtgraph as pg
    from pyqtgraph.Qt import QtWidgets
    from hipercam.plotting.qt.scene import FreeText

    texts, points, outline = [], 0, None
    for item in items:
        if isinstance(item, FreeText):
            texts.append(item.item.text())
        elif isinstance(item, pg.TextItem):
            texts.append(item.textItem.toPlainText())
        elif isinstance(item, pg.ArrowItem):
            pass  # an arrow's head; its line is in a path
        elif isinstance(item, pg.ScatterPlotItem):
            points += count_within(item.data["x"], item.data["y"], limits)
        elif isinstance(item, (QtWidgets.QGraphicsPathItem, QtWidgets.QGraphicsRectItem)):
            rect = (
                item.path().boundingRect()
                if isinstance(item, QtWidgets.QGraphicsPathItem)
                else item.rect()
            )
            outline = union(
                outline, rect.left(), rect.right(), min(rect.top(), rect.bottom()),
                max(rect.top(), rect.bottom()),
            )
    return texts, points, outline


def qt_summary(fig):
    """Summary of an in-process Qt figure."""
    win = qt_window(fig)
    image = []
    for view in win.image_panels:
        title, xlabel, ylabel = _qt_labels(view.plot)
        texts, points, outline = _qt_drawn(view.static + view.overlays, view.limits)
        windows = sorted(
            (item.rect.x(), item.rect.x() + item.rect.width(),
             item.rect.y(), item.rect.y() + item.rect.height())
            for item in view.images
        )
        image.append(dict(
            title=title, xlabel=xlabel, ylabel=ylabel, limits=_float(view.limits),
            windows=[_float(w) for w in windows], texts=sorted(texts), points=points,
            outline=_float(outline),
        ))
    xy = []
    for view in win.xy_panels:
        title, xlabel, ylabel = _qt_labels(view.plot)
        limits = _qt_limits(view.vb)
        texts, points, outline = _qt_drawn(view.overlays, limits)
        points += sum(count_within(s.data.t, s.data.f, limits) for s in view.series)
        xy.append(dict(
            title=title, xlabel=xlabel, ylabel=ylabel, limits=limits,
            series=[len(s.data) for s in view.series], texts=sorted(texts),
            points=points, outline=_float(outline),
        ))
    return dict(image=image, xy=xy)


def qt_click(fig, panel, x, y, key):
    """Arranges for the figure's next cursor to end with 'key' pressed at
    (x, y) in image panel 'panel'."""
    from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

    win = qt_window(fig)
    # let the panels' layout settle before mapping the position
    fig.refresh()
    QtWidgets.QApplication.processEvents()
    vb = win.image_panels[panel].plot.getViewBox()
    target = vb.mapViewToScene(QtCore.QPointF(x, y))

    def act():
        win._mouse_moved(target)
        win.keyPressEvent(
            QtGui.QKeyEvent(
                QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_Space,
                QtCore.Qt.KeyboardModifier.NoModifier, key,
            )
        )

    QtCore.QTimer.singleShot(50, act)


def pgplot_click(fake, fig, start, panel, x, y, key):
    """Arranges for the figure's next cursor, starting in image panel
    'start', to end with 'key' pressed at (x, y) in image panel 'panel'.
    pgcurs reports positions in the frame of the panel it starts in,
    extrapolated beyond it."""
    nx = fig._grid[0]
    xlo, xhi, ylo, yhi = fig._limits
    vx1, vx2, vy1, vy2 = fake.PANEL_VIEWPORT
    # panels across, and down (rows are numbered from the top)
    du = panel % nx - start % nx
    dv = start // nx - panel // nx
    fake.cursor = (
        x + du * (xhi - xlo) / (vx2 - vx1),
        y + dv * (yhi - ylo) / (vy2 - vy1),
        key,
    )



# matplotlib


def _mpl_drawn(artists, limits):
    """The texts, points (within limits) and outline of matplotlib artists
    drawn from primitives (and of the boxes and labels around CCD
    windows)."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, FancyArrowPatch
    from matplotlib.text import Text

    texts, points, outline = [], 0, None
    for artist in artists:
        if isinstance(artist, Text):
            texts.append(artist.get_text())
        elif isinstance(artist, Line2D):
            x, y = artist.get_xdata(), artist.get_ydata()
            if artist.get_linestyle() in ("None", "none", ""):
                points += count_within(x, y, limits)
            elif len(x):
                outline = union(outline, min(x), max(x), min(y), max(y))
        elif isinstance(artist, Circle):
            (x, y), r = artist.center, artist.radius
            outline = union(outline, x - r, x + r, y - r, y + r)
        elif isinstance(artist, FancyArrowPatch):
            (x1, y1), (x2, y2) = artist._posA_posB
            outline = union(outline, min(x1, x2), max(x1, x2), min(y1, y2), max(y1, y2))
    return texts, points, outline


def _mpl_panel(ax):
    return dict(
        title=ax.get_title(), xlabel=ax.get_xlabel(), ylabel=ax.get_ylabel(),
        limits=_float(ax.get_xlim() + ax.get_ylim()),
    )


def mpl_summary(fig):
    """Summary of a matplotlib figure."""
    from matplotlib.image import AxesImage

    image = []
    for panel in fig._image_panels:
        summary = _mpl_panel(panel.ax)
        artists = list(panel._animated())
        texts, points, outline = _mpl_drawn(artists, summary["limits"])
        windows = sorted(
            _float(artist.get_extent()) for artist in artists if isinstance(artist, AxesImage)
        )
        summary.update(windows=windows, texts=sorted(texts), points=points,
                       outline=_float(outline))
        image.append(summary)
    xy = []
    for panel in fig._xy_panels:
        summary = _mpl_panel(panel.ax)
        limits = summary["limits"]
        texts, points, outline = _mpl_drawn(panel._overlays, limits)
        points += sum(count_within(s.data.t, s.data.f, limits) for s in panel._series)
        summary.update(series=[len(s.data) for s in panel._series], texts=sorted(texts),
                       points=points, outline=_float(outline))
        xy.append(summary)
    return dict(image=image, xy=xy)


def mpl_click(fig, panel, x, y, key):
    """Arranges for the figure's next cursor to end with 'key' pressed at
    (x, y) in image panel 'panel'. The tests' matplotlib (Agg) shows no
    windows, so the figure is made to behave as if it did, and the key is
    pressed when the cursor starts waiting for it."""
    from matplotlib.backend_bases import KeyEvent

    fig.interactive = True
    canvas = fig.fig.canvas

    def wait(timeout=0):
        ax = fig._image_panels[panel].ax
        px, py = ax.transData.transform((x, y))
        canvas.callbacks.process("key_press_event", KeyEvent("key_press_event", canvas, key, px, py))

    canvas.start_event_loop = wait
