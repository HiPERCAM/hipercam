"""
Tests of the pyqtgraph backend and its plot server, run on Qt's offscreen
platform. Most draw in windows in the test's own process (the 'inprocess'
fixture), so that the tests can look at them; test_server starts a real
plot server of its own.
"""

import importlib
import os
import threading
import time
from unittest import mock

import numpy as np
import pytest

from hipercam import plotting
from hipercam.plotting import primitives, PanelSpec
from hipercam.plotting.scaling import ccd_levels, level_scale
from hipercam.plotting.style import Params, Symbol, LineStyle
from hipercam.tests.plotting import data as pdat

try:
    import pyqtgraph  # noqa: F401

    HAVE_PYQTGRAPH = True
except Exception:
    HAVE_PYQTGRAPH = False

needs_qt = pytest.mark.skipif(not HAVE_PYQTGRAPH, reason="needs pyqtgraph")


def load_png(path):
    import matplotlib.image as mpimg

    return mpimg.imread(path)


def window(fig, title):
    """The window that an in-process figure draws in."""
    return fig.transport.dispatcher.windows[title]


# The protocol's outbox, which coalesces messages


def test_outbox_coalescing():
    from hipercam.plotting.qt.protocol import Outbox

    box = Outbox()
    box.put(("open", "t", "1", "", 0, 0, False))
    box.put(("frame", "t", 0, "img1", 1, 2, True, ["a"]))
    box.put(("append", "t", 0, [1], [1], [0], [Symbol.FILLED_CIRCLE]))
    box.put(("frame", "t", 0, None, None, None, False, ["b"]))
    box.put(("frame", "t", 1, "imgX", 1, 2, True, []))
    box.put(("frame", "t", 0, "img2", 3, 4, True, ["c"]))
    box.put(("frame", "t", 0, None, None, None, False, ["d"]))
    box.put(("limits", "t", 0, 0, 10, None, None))
    box.put(("limits", "t", 0, None, 20, 1, 2))
    msgs = [m for tag, m in box.get_all()]
    assert [m[0] for m in msgs] == ["open", "frame", "append", "frame", "limits"]
    # the newer image replaced the older one, keeping later overlays only
    assert msgs[1] == ("frame", "t", 0, "img2", 3, 4, True, ["c", "d"])
    assert msgs[3][3] == "imgX"
    assert msgs[4] == ("limits", "t", 0, 0, 20, 1, 2)


def test_outbox_overlays_merge():
    from hipercam.plotting.qt.protocol import Outbox

    box = Outbox()
    box.put(("xy_draw", "t", 0, True, ["a"]))
    box.put(("xy_draw", "t", 0, False, ["b"]))
    ((tag, msg),) = box.get_all()
    assert msg == ("xy_draw", "t", 0, True, ["a", "b"])


def test_outbox_tags_separate():
    from hipercam.plotting.qt.protocol import Outbox

    box = Outbox()
    box.put(("frame", "t", 0, "a", 0, 1, True, []), tag=1)
    box.put(("frame", "t", 0, "b", 0, 1, True, []), tag=2)
    assert len(box.get_all()) == 2


def test_outbox_wait_empty():
    from hipercam.plotting.qt.protocol import Outbox

    box = Outbox()
    got = []

    def consume():
        while True:
            item = box.get(timeout=2)
            if item is None:
                return
            got.append(item)
            box.done()

    thread = threading.Thread(target=consume)
    thread.start()
    for n in range(5):
        box.put(("append", "t", n, [], [], [], []))
    assert box.wait_empty(5)
    assert len(got) == 5
    thread.join()


# Files


@needs_qt
def test_png(workdir):
    fig = plotting.open_figure("test", (8, 4), "im.png", backend="pyqtgraph")
    p1, p2 = fig.image_panels(["CCD 1", "CCD 2"], 2, (0.5, 512.5, 0.5, 384.5))
    mccd = pdat.make_mccd()
    p1.plot_ccd(mccd["1"], "p", (5, 99))
    p1.apertures(pdat.make_ccdaper())
    p2.plot_ccd(mccd["2"], "p", (5, 99))
    p2.defects(pdat.make_ccddefect())
    fig.close()
    img = load_png("im.png")
    assert img.shape[:2] == (340, 680)
    # plenty of non-white (image) pixels
    assert np.mean(img[:, :, :3].sum(axis=2) < 2.9) > 0.1


@needs_qt
def test_svg(workdir):
    fig = plotting.open_figure("test", (6, 4), "lc.svg", backend="pyqtgraph")
    (panel,) = fig.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
    panel.series("red", "green").append(
        np.arange(10.0), np.linspace(0, 1, 10), 0.05, Symbol.FILLED_CIRCLE
    )
    fig.close()
    with open("lc.svg") as fin:
        assert "<svg" in fin.read(1000)
    # it parses, and the closed paths that Qt 6.12 writes survive (bug 11.3)
    import xml.dom.minidom

    paths = xml.dom.minidom.parse("lc.svg").getElementsByTagName("path")
    assert paths


@needs_qt
def test_svg_close_paths():
    # pyqtgraph's SVG exporter, as wrapped, keeps each 'Z' where it was
    import importlib
    import xml.dom.minidom

    from hipercam.plotting.qt.scene import keep_svg_close_paths

    module = importlib.import_module("pyqtgraph.exporters.SVGExporter")
    keep_svg_close_paths()
    wrapped = module.correctCoordinates
    keep_svg_close_paths()  # wrapped once only
    assert module.correctCoordinates is wrapped
    doc = xml.dom.minidom.parseString(
        '<svg><g transform="matrix(2,0,0,2,10,0)">'
        '<path d="M0,0 L1,0 L1,1 Z M2,2 L3,2 Z"/></g></svg>'
    )
    node = doc.documentElement
    module.correctCoordinates(node, [], None, {})
    d = node.getElementsByTagName("path")[0].getAttribute("d").split()
    assert d == ["M10.0,0.0", "L12.0,0.0", "L12.0,2.0", "Z", "M14.0,4.0", "L16.0,4.0", "Z"]


@needs_qt
def test_image_orientation(workdir):
    # high values (black) at the top, row 0 at the bottom
    from hipercam.window import Window, Winhead
    from hipercam.group import Group
    from hipercam.ccd import CCD

    data = np.repeat(np.linspace(0, 1, 100, dtype=np.float32)[:, None], 100, axis=1)
    winds = Group(Window)
    winds["E"] = Window(Winhead(1, 1, 100, 100, 1, 1, "LL"), data)
    ccd = CCD(winds, 100, 100)
    fig = plotting.open_figure("test", (4, 4), "o.png", backend="pyqtgraph")
    (panel,) = fig.image_panels([""], 1, (0.5, 100.5, 0.5, 100.5))
    panel.show_ccd(ccd, 0.0, 1.0)
    fig.close()
    img = load_png("o.png")[:, :, :3].sum(axis=2)
    col = img[:, img.shape[1] // 2]
    dark = np.where(col < 0.3)[0]
    light = np.where(col > 2.7)[0]
    assert dark.mean() < light.mean()  # dark rows nearer the top


@needs_qt
def test_reduction(workdir):
    from hipercam.scripts.reduce import ReductionPlotter

    rf = pdat.make_rfile()
    plotter = ReductionPlotter(rf, ["1", "2"], 2, None, implot=False, lcplot=True,
                               psfplot=False, tkeep=5.0, backend="pyqtgraph",
                               plotfiles={"lc": "lc.png"})
    for results in pdat.make_results(300, 2):
        plotter.update(results)
    win = plotter.lcfig.transport.dispatcher.owners[plotter.lcfig.token]
    top = win.xy_panels[0].plot.getViewBox()
    plotter.close()
    (x1, x2), (y1, y2) = top.viewRange()
    assert (x1, x2) == (5.0, 10.0)
    assert top.state["yInverted"]
    assert os.path.getsize("lc.png") > 10000


# Mouse and keyboard


def press_key(win, char):
    from pyqtgraph.Qt import QtCore, QtGui

    win.keyPressEvent(
        QtGui.QKeyEvent(
            QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_Space,
            QtCore.Qt.KeyboardModifier.NoModifier, char,
        )
    )


def drag(vb, start, end, shift):
    """Drags with the left button across ViewBox 'vb' from data position
    'start' to 'end', with or without Shift held."""
    import pyqtgraph as pg
    from pyqtgraph.Qt import QtCore

    Qt = QtCore.Qt
    down = pg.Point(vb.mapFromView(QtCore.QPointF(*start)))
    up = pg.Point(vb.mapFromView(QtCore.QPointF(*end)))

    class Drag:
        def __init__(self, stage, pos, last):
            self.stage, self._pos, self._last = stage, pos, last

        def isStart(self):
            return self.stage == "start"

        def isFinish(self):
            return self.stage == "finish"

        def button(self):
            return Qt.MouseButton.LeftButton

        def modifiers(self):
            return (
                Qt.KeyboardModifier.ShiftModifier if shift
                else Qt.KeyboardModifier.NoModifier
            )

        def pos(self):
            return self._pos

        def lastPos(self):
            return self._last

        def buttonDownPos(self, button=None):
            return down

        def accept(self):
            pass

    vb.mouseDragEvent(Drag("start", down, down))
    vb.mouseDragEvent(Drag("finish", up, down))


def double_click(win, vb):
    from pyqtgraph.Qt import QtCore

    pos = vb.sceneBoundingRect().center()
    event = mock.Mock()
    event.double.return_value = True
    event.button.return_value = QtCore.Qt.MouseButton.LeftButton
    event.scenePos.return_value = pos
    win._mouse_clicked(event)


@needs_qt
def test_cursor(workdir, inprocess):
    from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

    fig = plotting.open_figure("cursor", backend="pyqtgraph")
    (panel,) = fig.image_panels(["CCD 1"], 1, (0.5, 512.5, 0.5, 384.5))
    panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
    fig.refresh()
    win = window(fig, "cursor")

    def press():
        event = QtGui.QKeyEvent(
            QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_A,
            QtCore.Qt.KeyboardModifier.NoModifier, "a",
        )
        QtWidgets.QApplication.postEvent(win, event)

    QtCore.QTimer.singleShot(50, press)
    assert panel.cursor(100.0, 200.0) == (100.0, 200.0, "a")
    assert win.active_cursor is None
    fig.close()


@needs_qt
def test_rect_zoom_images(workdir, inprocess):
    # Shift+drag zooms all image panels of a window to a rectangle (kept at
    # equal X and Y scales); a plain drag pans; a double-click restores the
    # limits
    from pyqtgraph.Qt import QtWidgets

    fig = plotting.open_figure("rect zoom images", (8, 4), backend="pyqtgraph")
    fig.image_panels(["CCD 1", "CCD 2"], 2, (0.5, 512.5, 0.5, 384.5))
    fig.refresh()
    QtWidgets.QApplication.processEvents()
    win = window(fig, "rect zoom images")
    vb1, vb2 = (panel.plot.getViewBox() for panel in win.image_panels)

    drag(vb1, (100, 100), (200, 180), shift=True)
    (x1, x2), (y1, y2) = vb1.viewRange()
    # the rectangle is shown, one axis widened to keep the scales equal
    assert x1 <= 100.5 and x2 >= 199.5 and y1 <= 100.5 and y2 >= 179.5
    assert x2 - x1 < 250
    assert y2 - y1 < 200
    # (linked by value, so the last digit may differ)
    np.testing.assert_allclose(vb2.viewRange(), vb1.viewRange(), rtol=1e-12)

    # plain drag pans: same size, shifted
    before = vb1.viewRange()
    drag(vb1, (150, 150), (140, 150), shift=False)
    (x1, x2), (y1, y2) = vb1.viewRange()
    assert x2 - x1 == pytest.approx(before[0][1] - before[0][0])
    assert x1 == pytest.approx(before[0][0] + 10)

    double_click(win, vb2)
    for vb in (vb1, vb2):
        (x1, x2), (y1, y2) = vb.viewRange()
        assert x1 <= 0.5 and x2 >= 512.5 and y1 <= 0.5 and y2 >= 384.5
    fig.close()


@needs_qt
def test_rect_zoom_xy(workdir, inprocess):
    # Shift+drag zooms an XY panel to a rectangle, the other panels of the
    # stack following in X; a double-click restores the limits
    from pyqtgraph.Qt import QtWidgets

    fig = plotting.open_figure("rect zoom xy", (6, 6), backend="pyqtgraph")
    fig.xy_panels(
        [PanelSpec("Flux", 0, 10, 0, 1), PanelSpec("FWHM", 0, 10, 0, 5)], "Time"
    )
    fig.refresh()
    QtWidgets.QApplication.processEvents()
    win = window(fig, "rect zoom xy")
    top, bottom = (panel.plot.getViewBox() for panel in win.xy_panels)

    drag(top, (2, 0.2), (5, 0.6), shift=True)
    (x1, x2), (y1, y2) = top.viewRange()
    assert (x1, x2, y1, y2) == pytest.approx((2, 5, 0.2, 0.6), abs=5e-7)
    assert bottom.viewRange()[0] == [x1, x2]
    assert bottom.viewRange()[1] == [0.0, 5.0]

    double_click(win, bottom)
    assert top.viewRange() == [[0.0, 10.0], [0.0, 1.0]]
    assert bottom.viewRange() == [[0.0, 10.0], [0.0, 5.0]]
    fig.close()


@needs_qt
def test_close_shortcut(workdir, inprocess):
    # Ctrl+W (Cmd+W on macOS) closes, i.e. hides, a window
    from pyqtgraph.Qt import QtCore, QtTest, QtWidgets

    fig = plotting.open_figure("close shortcut", backend="pyqtgraph")
    fig.image_panels(["CCD 1"], 1, (0.5, 512.5, 0.5, 384.5))
    fig.refresh()
    win = window(fig, "close shortcut")
    win.activateWindow()
    QtWidgets.QApplication.processEvents()
    assert win.isVisible()
    QtTest.QTest.keyClick(
        win, QtCore.Qt.Key.Key_W, QtCore.Qt.KeyboardModifier.ControlModifier
    )
    QtWidgets.QApplication.processEvents()
    assert win.closed
    assert not win.isVisible()
    fig.close()


@needs_qt
def test_figure_cursor_and_events(workdir, inprocess):
    # the figure's cursor reports the panel the mouse is over; key presses
    # with no cursor active are queued for Figure.events
    from pyqtgraph.Qt import QtCore, QtWidgets

    fig = plotting.open_figure("figure cursor and events", backend="pyqtgraph")
    panels = fig.image_panels(["1", "2"], 2, (0.5, 512.5, 0.5, 384.5))
    for panel, ccd in zip(panels, pdat.make_mccd().values()):
        panel.plot_ccd(ccd, "p", (5, 99))
    fig.transport.sync()
    win = window(fig, "figure cursor and events")
    assert fig.live_events
    vb = win.image_panels[1].plot.getViewBox()
    # let the panels' layout settle before mapping the position
    fig.refresh()
    QtWidgets.QApplication.processEvents()
    target = vb.mapViewToScene(QtCore.QPointF(200.0, 100.0))

    def act():
        win._mouse_moved(target)
        press_key(win, "x")

    QtCore.QTimer.singleShot(50, act)
    pid, x, y, key = fig.cursor(10.0, 10.0, 0)
    assert (pid, key) == (1, "x")
    assert (x, y) == pytest.approx((200.0, 100.0), abs=5e-7)

    # no cursor active: the key is queued, and collected once
    assert fig.events() == []
    press_key(win, " ")
    events = fig.events()
    assert len(events) == 1
    assert (events[0][0], events[0][3]) == (1, " ")
    assert events[0][1] == pytest.approx(200.0, abs=5e-7)
    assert fig.events() == []
    fig.close()


@needs_qt
def test_mouse_buttons(workdir, inprocess):
    # mouse buttons end a cursor as 'left', 'middle' or 'right'
    from pyqtgraph.Qt import QtCore

    Qt = QtCore.Qt

    class Click:
        def __init__(self, pos, button):
            self.pos, self.btn = pos, button

        def scenePos(self):
            return self.pos

        def button(self):
            return self.btn

        def double(self):
            return False

        def accept(self):
            pass

    fig = plotting.open_figure("mouse buttons", backend="pyqtgraph")
    (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
    panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
    fig.transport.sync()
    win = window(fig, "mouse buttons")
    vb = win.image_panels[0].plot.getViewBox()
    target = vb.mapViewToScene(QtCore.QPointF(200.0, 100.0))
    for button, name in ((Qt.MouseButton.LeftButton, "left"),
                         (Qt.MouseButton.MiddleButton, "middle"),
                         (Qt.MouseButton.RightButton, "right")):
        QtCore.QTimer.singleShot(
            50, lambda b=button: win._mouse_clicked(Click(target, b))
        )
        assert fig.cursor(10.0, 10.0, 0)[3] == name
    fig.close()


# Windows


@needs_qt
def test_window_closed(workdir, inprocess):
    # closing a window tells its figure, which then reports it closed; a
    # cursor in it ends at once with 'q'
    fig = plotting.open_figure("window closed", backend="pyqtgraph")
    fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
    fig.transport.sync()
    assert fig.is_open
    window(fig, "window closed").close()
    assert not fig.is_open
    assert fig.cursor(1.0, 2.0, 0) == (0, 1.0, 2.0, "q")
    fig.close()
    # the next figure with that title gets a new, open window
    fig = plotting.open_figure("window closed", backend="pyqtgraph")
    fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
    fig.transport.sync()
    assert fig.is_open
    fig.close()


@needs_qt
def test_notices_reach_figures():
    # the socket transport's reader passes the server's unprompted messages
    # to the figure they are for, and replies to the caller
    import pickle
    import queue

    from hipercam.plotting.qt.client import SocketTransport

    messages = [("view", "t1", 0, 2.0, 3.0), ("closed", "t1"), ("closed", "t2"),
                ("sync",)]

    class Conn:
        def recv_bytes(self):
            if not messages:
                raise EOFError
            return pickle.dumps(messages.pop(0))

    got = []
    transport = SocketTransport.__new__(SocketTransport)
    transport.conn, transport.alive = Conn(), False
    transport._replies, transport._listeners = queue.Queue(), {}
    transport.add_listener("t1", lambda *args: got.append(args))
    transport._read_loop()
    assert got == [("view", 0, 2.0, 3.0), ("closed",)]
    assert transport._replies.get_nowait() == ("sync",)


@needs_qt
def test_limits_keep_zoom(workdir, inprocess):
    # setting X limits or panning keeps the user's zoom in Y and X
    fig = plotting.open_figure("limits keep zoom", backend="pyqtgraph", default_size=(6, 3))
    (panel,) = fig.xy_panels([PanelSpec("y", 0, 10, 0, 100)], "x")
    fig.transport.sync()
    win = window(fig, "limits keep zoom")
    assert win.width() / win.height() == pytest.approx(2.0, abs=5e-3)
    vb = win.xy_panels[0].plot.getViewBox()
    vb.setRange(xRange=(2, 4), yRange=(20, 30), padding=0)  # user zoom
    panel.set_limits(x1=5, x2=15)
    fig.transport.sync()
    assert vb.viewRange() == [[5.0, 15.0], [20.0, 30.0]]
    vb.setRange(xRange=(6, 8), padding=0)
    panel.pan(3)
    fig.transport.sync()
    assert vb.viewRange()[0] == [9.0, 11.0]
    fig.close()
    # an existing window keeps its size
    win.resize(500, 400)
    fig = plotting.open_figure("limits keep zoom", backend="pyqtgraph", default_size=(6, 3))
    fig.transport.sync()
    assert (win.width(), win.height()) == (500, 400)
    fig.close()


@needs_qt
def test_pan_stack(workdir, inprocess):
    # each panel of a stack pans itself; panning all of them pans the stack
    # once, not once per panel
    fig = plotting.open_figure("pan stack", backend="pyqtgraph")
    top, bottom = fig.xy_panels(
        [PanelSpec("a", 0, 10, 0, 1), PanelSpec("b", 0, 10, 0, 1)], "x"
    )
    for panel in (top, bottom):
        panel.pan(5)
    fig.transport.sync()
    win = window(fig, "pan stack")
    for view in win.xy_panels:
        assert view.vb.viewRange()[0] == [5.0, 15.0]
        assert view.limits[:2] == [5.0, 15.0]
    # a drag in one panel still moves the stack
    win.xy_panels[0].vb.setXRange(7, 17, padding=0)
    assert win.xy_panels[1].vb.viewRange()[0] == [7.0, 17.0]
    fig.close()


@needs_qt
def test_reused_window_layout(workdir, inprocess):
    # a window that held XY panels, re-used for image panels, lays them out
    # as a new window does: XY panels leave the grid's spacing at 0 (bug 11.5)
    from pyqtgraph.Qt import QtWidgets

    def image_sizes(title):
        fig = plotting.open_figure(title, (8, 6), backend="pyqtgraph")
        return fig, image_panel_sizes(fig, title)

    def image_panel_sizes(fig, title):
        fig.image_panels(["1", "2", "3"], 2, (0.5, 512.5, 0.5, 384.5))
        fig.refresh()
        QtWidgets.QApplication.processEvents()
        win = window(fig, title)
        win.fit_image_panels()
        QtWidgets.QApplication.processEvents()
        return [
            (p.plot.pos().x(), p.plot.pos().y(), p.plot.width(), p.plot.height())
            for p in win.image_panels
        ]

    fig, fresh = image_sizes("new window layout")
    fig.close()
    assert len({size[2:] for size in fresh}) == 1

    fig = plotting.open_figure("reused window layout", (8, 6), backend="pyqtgraph")
    fig.xy_panels(
        [PanelSpec("Flux", 0, 10, 0, 1, 3), PanelSpec("FWHM", 0, 10, 0, 5, 1)], "Time"
    )
    fig.refresh()
    QtWidgets.QApplication.processEvents()
    assert image_panel_sizes(fig, "reused window layout") == fresh
    fig.close()


@needs_qt
def test_linked_image_panels(workdir, inprocess):
    fig = plotting.open_figure("linked image panels", backend="pyqtgraph")
    panels = fig.image_panels(["1", "2", "3"], 2, (0.5, 512.5, 0.5, 384.5))
    mccd = pdat.make_mccd(nccd=3)
    for panel, ccd in zip(panels, mccd.values()):
        panel.plot_ccd(ccd, "p", (5, 99))
    fig.transport.sync()
    win = window(fig, "linked image panels")
    views = [p.plot.getViewBox() for p in win.image_panels]
    views[1].setRange(xRange=(100, 200), yRange=(50, 150), padding=0)
    (x1, x2), (y1, y2) = views[1].viewRange()
    for vb in (views[0], views[2]):
        (a1, a2), (b1, b2) = vb.viewRange()
        assert (a1, a2, b1, b2) == pytest.approx((x1, x2, y1, y2), abs=5e-4)
    views[2].translateBy(x=30, y=-20)
    assert views[0].viewRange()[0][0] == pytest.approx(x1 + 30, abs=5e-4)
    assert views[1].viewRange()[1][0] == pytest.approx(y1 - 20, abs=5e-4)
    fig.close()


@needs_qt
def test_context_menu_numpy_limits(workdir, inprocess):
    # numpy limits once left numpy bools in the ViewBox state, which PyQt
    # rejected when the right-click menu was raised (no menu appeared)
    fig = plotting.open_figure("context menu numpy limits", backend="pyqtgraph")
    lo, hi = np.float64(0.5), np.float64(100.5)
    fig.image_panels(["CCD"], 1, (lo, hi, hi, lo))
    fig.transport.sync()
    win = window(fig, "context menu numpy limits")
    vb = win.image_panels[0].vb
    assert type(vb.state["yInverted"]) is bool
    vb.menu.updateState()
    fig.xy_panels([PanelSpec("f", lo, hi, hi, lo)], "t")
    fig.transport.sync()
    vb = win.xy_panels[0].vb
    assert type(vb.state["yInverted"]) is bool
    vb.menu.updateState()
    fig.close()


@needs_qt
def test_window_labels_hidden_out_of_view(workdir, inprocess):
    from hipercam.plotting.qt.scene import FreeText

    fig = plotting.open_figure("window labels hidden out of view", backend="pyqtgraph")
    (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
    panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
    fig.transport.sync()
    view = window(fig, "window labels hidden out of view").image_panels[0]
    labels = {lab.item.text(): lab for lab in view.static if isinstance(lab, FreeText)}
    assert sorted(labels) == ["E1", "F1"]
    assert all(lab.item.isVisible() for lab in labels.values())
    # zoom on window F1 (lower-left corner at 280.5, 200.5): E1's corner
    # (20.5, 10.5) goes out of view
    vb = view.plot.getViewBox()
    vb.setRange(xRange=(250, 480), yRange=(180, 360), padding=0)
    fig.transport.sync()  # the view updates its transform when painting
    assert not labels["E1"].item.isVisible()
    assert labels["F1"].item.isVisible()
    view.reset_range()
    fig.transport.sync()
    assert labels["E1"].item.isVisible()
    fig.close()


# Style


@needs_qt
def test_colour_map(workdir, inprocess):
    from hipercam.plotting import cmaps
    from hipercam.plotting.qt.fastitems import FastImageItem

    assert cmaps.lut("Greys") is cmaps.GREY
    assert cmaps.lut(None) is cmaps.GREY
    with pytest.raises(ValueError):
        cmaps.lut("no-such-map")
    hot = cmaps.lut("hot")
    assert hot.shape == (256, 3)
    fig = plotting.open_figure("colour map", backend="pyqtgraph")
    (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5), cmap="hot")
    panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
    fig.transport.sync()
    view = window(fig, "colour map").image_panels[0]
    item = [i for i in view.images if isinstance(i, FastImageItem)][0]
    assert np.array_equal(item.lut, cmaps.to_argb32(hot))
    fig.close()


@needs_qt
def test_symbols_and_line_styles():
    # every symbol and line style has a Qt equivalent
    from hipercam.plotting.qt import scene

    assert set(scene._SYMBOLS) | {Symbol.DOT} == set(Symbol)
    assert set(scene._PEN_STYLES) == set(LineStyle)
    for symbol in Symbol:
        assert "symbol" in scene.symbol_style(symbol, 5, "red")


@needs_qt
def test_fixed_sizes(workdir, inprocess):
    # text has the style's size in points whatever the number of panels
    import pyqtgraph as pg
    from hipercam.plotting.qt.scene import FreeText

    fig = plotting.open_figure("fixed sizes", backend="pyqtgraph")
    for npanel in (1, 4):
        panels = fig.image_panels([str(n) for n in range(npanel)], 2,
                                  (0.5, 512.5, 0.5, 384.5))
        panels[0].plot_ccd(pdat.make_ccd(), "p", (5, 99))
        panels[0].apertures(pdat.make_ccdaper())
        fig.transport.sync()
        view = window(fig, "fixed sizes").image_panels[0]
        font = view.plot.getAxis("bottom").style["tickFont"]
        assert font.pointSizeF() == Params["axis.number.fs"]
        labels = [lab for lab in view.static if isinstance(lab, FreeText)]
        assert labels[0].item.font().pointSizeF() == Params["win.label.fs"]
        texts = [item for item in view.overlays if isinstance(item, pg.TextItem)]
        assert texts
        for text in texts:
            font = text.textItem.font()
            assert font.pointSizeF() == Params["aper.label.fs"]
            assert font.bold()
            # on the style's translucent box
            fill = text.fill.color()
            assert fill.getRgbF()[:3] == pytest.approx(Params["text.box.col"], abs=0.01)
            assert fill.alphaF() == pytest.approx(Params["text.box.alpha"], abs=0.01)
    # XY panels have sizes of their own
    fig.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
    fig.transport.sync()
    view = window(fig, "fixed sizes").xy_panels[0]
    font = view.plot.getAxis("left").style["tickFont"]
    assert font.pointSizeF() == Params["xy.axis.number.fs"]
    fig.close()


# Images: sampling, the colour kernels, stacking


@needs_qt
def test_stride_slice():
    from hipercam.plotting.qt.fastitems import stride_slice

    assert stride_slice(50, 7, 100) == slice(0, 50, 1)
    # step: the smallest power of two leaving at most nmax
    sl = stride_slice(1000, 0, 100)
    assert sl.step == 16
    assert len(range(1000)[sl]) <= 100
    # anchored on the absolute index: the same points as the range moves
    a = set(range(1000)[stride_slice(1000, 0, 100)])
    b = {i + 37 for i in range(1000)[stride_slice(1000, 37, 100)]}
    assert all(i % 16 == 0 for i in a | b)
    assert a & set(range(37, 1000)) == b & set(range(1000))


@needs_qt
def test_argb_kernel():
    from hipercam.plotting.qt.fastitems import GREY_ARGB, _to_argb

    img = np.array([[0.0, 50.0, 100.0, 200.0, np.nan]], dtype=np.float32)
    out = np.empty((1, 5), dtype=np.uint32)
    _to_argb(img, 1, 1, np.float32(0.0), np.float32(2.55), GREY_ARGB, out)
    grey = out & 0xFF
    # low white, high black, NaN black
    assert list(grey[0]) == [255, 128, 0, 0, 0]
    assert np.all(out >> 24 == 0xFF)
    out2 = np.empty((1, 3), dtype=np.uint32)
    _to_argb(img, 1, 2, np.float32(0.0), np.float32(2.55), GREY_ARGB, out2)
    assert list(out2[0] & 0xFF) == [255, 0, 0]
    # an arbitrary colour table
    lut = np.arange(256, dtype=np.uint32) * 7
    _to_argb(img, 1, 1, np.float32(0.0), np.float32(2.55), lut, out)
    assert list(out[0]) == [0, 127 * 7, 255 * 7, 255 * 7, 255 * 7]


@needs_qt
def test_argb_cpp():
    from hipercam.plotting.qt import fastitems

    assert fastitems.HAVE_CPP, "C++ extension _display_cpp not built"
    lut = fastitems.GREY_ARGB
    rng = np.random.default_rng(2)
    img = rng.normal(500, 200, (300, 401)).astype(np.float32)
    for s in (1, 3):
        shape = ((300 + s - 1) // s, (401 + s - 1) // s)
        out = np.empty(shape, dtype=np.uint32)
        fastitems._to_argb(img, s, s, np.float32(100.0), np.float32(0.5), lut, out)
        ref = np.clip(255.0 - (img[::s, ::s] - 100.0) * 0.5, 0, 255).astype(int)
        assert np.abs((out & 0xFF).astype(int) - ref).max() <= 1
    with pytest.raises(TypeError):
        fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut, np.empty((300, 401), np.int32))
    with pytest.raises(RuntimeError):
        fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut, np.empty((3, 4), np.uint32))
    with pytest.raises(RuntimeError):
        fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut[:10], np.empty((300, 401), np.uint32))


@needs_qt
def test_levels_kernel():
    # colour table indices, then the table, must give exactly the pixels
    # that converting the intensities directly does, in C++ and numpy
    from hipercam.plotting import scaling
    from hipercam.plotting.qt import fastitems

    rng = np.random.default_rng(4)
    img = rng.normal(500, 200, (301, 402)).astype(np.float32)
    img[0, :3] = [np.nan, np.inf, -np.inf]
    lut = np.arange(256, dtype=np.uint32) * 7 + 3
    np_levels = scaling._to_levels.__module__ == scaling.__name__
    for vmin, vmax in ((100.0, 900.0), (900.0, 100.0)):
        lo, scale = level_scale(vmin, vmax)
        levels = scaling._to_levels(img, lo, scale)
        assert levels.dtype == np.uint8
        if not np_levels:
            v = np.nan_to_num((img - lo) * scale, nan=255.0)
            ref = np.clip(v, 0.0, 255.0).astype(np.uint8)
            assert np.array_equal(levels, ref)
        for s in (1, 3):
            shape = ((301 + s - 1) // s, (402 + s - 1) // s)
            direct = np.empty(shape, dtype=np.uint32)
            via = np.empty(shape, dtype=np.uint32)
            fastitems._to_argb(img, s, s, lo, scale, lut, direct)
            fastitems._levels_to_argb(levels, s, s, lut, via)
            assert np.array_equal(direct, via)


@needs_qt
def test_sample_image():
    from hipercam.plotting.qt.client import sample_image

    image = ccd_levels(pdat.make_fullframe_ccd(), 0.0, 3000.0)
    # no scale yet: the image itself
    assert sample_image(image, None, None) == (image, None)
    # screen pixels smaller than data pixels: no sampling needed
    assert sample_image(image, 0.5, 0.5) == (image, None)
    # 4.7 and 2.2 data pixels per device pixel: every 4th and 2nd
    sampled, steps = sample_image(image, 4.7, 2.2)
    assert steps == ((2, 4),) * 4
    for wsamp, wimg in zip(sampled.windows, image.windows):
        assert np.array_equal(wsamp.data, wimg.data[::2, ::4])
        assert wsamp.data.flags.c_contiguous
        assert (wsamp.label, wsamp.extent) == (wimg.label, wimg.extent)
    assert (sampled.nxtot, sampled.nytot) == (image.nxtot, image.nytot)


@needs_qt
def test_zoom_resamples(workdir, inprocess):
    from hipercam.plotting.qt.fastitems import FastImageItem

    fig = plotting.open_figure("zoom resamples", backend="pyqtgraph")
    (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
    panel.show_ccd(pdat.make_fullframe_ccd(), 0.0, 3000.0)
    fig.transport.sync()
    win = window(fig, "zoom resamples")
    win.resize(400, 300)
    fig.transport.sync()
    view = win.image_panels[0]
    items = [i for i in view.images if isinstance(i, FastImageItem)]
    assert items
    assert max(items[0].strides) > 1
    view.plot.getViewBox().setRange(xRange=(1, 50), yRange=(1, 40), padding=0)
    fig.transport.sync()
    assert items[0].strides == (1, 1)
    fig.close()


@needs_qt
def test_sampled_image_draws_same(workdir, inprocess):
    # an image sampled by the client at the panel's scale must give the same
    # screen pixels as the whole image sampled by the server
    from hipercam.plotting.qt.client import sample_image
    from hipercam.plotting.qt.fastitems import FastImageItem

    fig = plotting.open_figure("sampled image draws same", backend="pyqtgraph")
    (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
    ccd = pdat.make_fullframe_ccd()
    win = window(fig, "sampled image draws same")
    for size in ((400, 300), (900, 700)):
        win.resize(*size)
        panel.show_ccd(ccd, 0.0, 3000.0)
        fig.transport.sync()
        view = win.image_panels[0]
        items = [i for i in view.images if isinstance(i, FastImageItem)]
        full = [item.buf.copy() for item in items]
        assert max(items[0].strides) > 1
        ux, uy = view.vb.viewPixelSize()
        dpr = win.devicePixelRatioF()
        sampled, steps = sample_image(ccd_levels(ccd, 0.0, 3000.0), ux / dpr, uy / dpr)
        assert steps is not None
        view.resample(sampled)
        fig.transport.sync()
        items = [i for i in view.images if isinstance(i, FastImageItem)]
        for item, buf in zip(items, full):
            assert item.strides == (1, 1)
            assert np.array_equal(item.buf, buf)
    fig.close()


@needs_qt
def test_images_below_overlays(workdir, inprocess):
    # the image stays below what is drawn on it when the program sends it
    # sampled differently, as it does after a zoom (new image items, as the
    # sampled image has a new shape)
    from hipercam.plotting.qt.client import sample_image
    from hipercam.plotting.qt.fastitems import FastImageItem

    fig = plotting.open_figure("images below overlays", backend="pyqtgraph")
    (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
    image = ccd_levels(pdat.make_fullframe_ccd(), 0.0, 3000.0)
    panel.show_ccd(pdat.make_fullframe_ccd(), 0.0, 3000.0)
    panel.draw([primitives.Circle(25.0, 20.0, 5.0, "red")])
    fig.transport.sync()
    view = window(fig, "images below overlays").image_panels[0]
    old = list(view.images)
    view.resample(sample_image(image, 4.0, 4.0)[0])
    images = [i for i in view.images if isinstance(i, FastImageItem)]
    assert images and images[0] not in old
    # the scene's items, topmost first
    order = view.plot.scene().items()
    top_image = min(order.index(item) for item in images)
    assert view.overlays
    for item in view.overlays + view.static:
        item = getattr(item, "item", item)  # FreeText wraps its item
        assert order.index(item) < top_image
    fig.close()


# Window memory


@needs_qt
def test_window_geometry(workdir, inprocess):
    # a new window takes the geometry asked for, and reports it; a window
    # already open keeps its own; a window the user closes reports where it
    # was
    fig = plotting.open_figure("window geometry", (5, 4, 120, 80), backend="pyqtgraph")
    fig.transport.sync()
    width, height, xpos, ypos = fig.geometry()
    assert (width, height) == pytest.approx((5, 4), abs=0.02)
    assert (xpos, ypos) == (120, 80)

    fig2 = plotting.open_figure("window geometry", (3, 2, 10, 10), backend="pyqtgraph")
    fig2.transport.sync()
    assert fig2.geometry() == (width, height, xpos, ypos)
    # the first figure no longer owns the window
    assert fig.geometry() is None

    window(fig2, "window geometry").close()
    assert not fig2.is_open
    assert fig2.geometry() == (width, height, xpos, ypos)
    fig2.close()
    fig.close()


@needs_qt
def test_reduction_memory(workdir, inprocess, stored_defaults):
    # reduce's plots store their windows' geometries when closed
    red = importlib.import_module("hipercam.scripts.reduce")

    plotter = red.ReductionPlotter(
        pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5),
        backend="pyqtgraph", geometries={"lc": (6, 5, 30, 40)},
        memory=("reduce", []),
    )
    plotter.close()
    width, xpos, ypos = stored_defaults("reduce", ["lcwidth", "lcxpos", "lcypos"])
    assert width == pytest.approx(6, abs=0.02)
    assert (xpos, ypos) == (30, 40)
    # the image window too, at its default size
    assert stored_defaults("reduce", ["imwidth"])[0] > 0


@needs_qt
def test_rtplot_memory(workdir, inprocess, stored_defaults):
    # rtplot opens its window where asked, and stores where it was
    from hipercam.scripts.rtplot import rtplot

    pdat.write_frames()
    args = [a for a in pdat.RTPLOT_ARGS if not a.startswith(("imwidth", "imheight"))]
    rtplot(["rtplot", "defect=none", "profit=no", "imwidth=5", "imheight=4",
            "imxpos=50", "imypos=60", "memory=yes"] + args)
    assert stored_defaults("rtplot", ["imxpos", "imypos"]) == [50, 60]


# rtplot's target selection and profile fits


@needs_qt
def test_rtplot_profile_fits(workdir, inprocess, monkeypatch, capsys):
    # targets in two CCDs, a one-off fit with the space bar, the radial
    # profile and FWHM history plots
    from hipercam.plotting.qt import client
    from hipercam.scripts.rtplot import rtplot, FIT_SIZE, FWHM_SIZE

    pdat.write_frames(4)
    clicks = iter([(0, 81.0, 61.0, "a"), (1, 340.0, 260.0, " "), (0, 400.0, 300.0, "a"),
                   (0, 0.0, 0.0, "q")])
    calls = []
    real_events = client.QtFigure.events

    def events(fig):
        calls.append(real_events(fig))
        return [(1, 79.0, 59.0, " ")] if len(calls) == 2 else []

    monkeypatch.setattr(client.QtFigure, "cursor", lambda *args: next(clicks))
    monkeypatch.setattr(client.QtFigure, "events", events)
    rtplot(["rtplot", "defect=none", "cmap=viridis", "profit=yes", "fwnmax=2",
            "fwymax=2", "fwhm=5"] + pdat.RTPLOT_ARGS)
    out = capsys.readouterr().out
    assert "2 targets selected" in out
    assert "no target added" in out  # the miss
    assert "one-off profile fit" in out
    # the targets are in different CCDs, so no angle
    assert "From target 1 to 2" not in out
    assert calls[0] == []  # the real message path works
    windows = client._inprocess[False].dispatcher.windows
    FITS, FWHMS = "rtplot: profile fits", "rtplot: FWHM history"
    assert len(windows[FITS].xy_panels) == 2  # one per target
    (fwhm,) = windows[FWHMS].xy_panels
    assert [len(s.data) for s in fwhm.series] == [4, 4]
    assert fwhm.series[0].data.f[-1] == pytest.approx(3.9, abs=0.05)
    # scrolled along by one frame; Y extended to show FWHMs > fwymax
    (x1, x2), (y1, y2) = fwhm.plot.getViewBox().viewRange()
    assert (x1, x2) == (1.0, 5.0)
    assert y2 > 4.87
    # new windows take the shapes suited to the plots
    for name, (w, h) in ((FITS, FIT_SIZE), (FWHMS, FWHM_SIZE)):
        assert windows[name].width() / windows[name].height() == pytest.approx(
            w / h, abs=5e-3
        )


@needs_qt
def test_rtplot_angle(workdir, inprocess, monkeypatch, capsys):
    # two targets in the same CCD: the angle between them is reported
    from hipercam.plotting.qt import client
    from hipercam.scripts.rtplot import rtplot

    pdat.write_frames(2)
    clicks = iter([(0, 81.0, 61.0, "a"), (0, 340.0, 260.0, "a"), (0, 0.0, 0.0, "q")])
    monkeypatch.setattr(client.QtFigure, "cursor", lambda *args: next(clicks))
    rtplot(["rtplot", "defect=none", "profit=yes", "fwnmax=10", "fwhm=5"]
           + pdat.RTPLOT_ARGS)
    assert "From target 1 to 2" in capsys.readouterr().out


@needs_qt
def test_rtplot_closed_while_selecting(workdir, inprocess, monkeypatch, capsys):
    # closing the image window while selecting targets finishes the
    # selection, as 'q' does: rtplot carries on in a new window
    from hipercam.plotting.qt import client
    from hipercam.scripts.rtplot import rtplot

    pdat.write_frames(3)
    clicks = iter([(0, 81.0, 61.0, "a"), None])

    def cursor(fig, x, y, panel=0):
        click = next(clicks)
        if click is None:
            window(fig, "rtplot: images").close()
            return (panel, x, y, "q")
        return click

    monkeypatch.setattr(client.QtFigure, "cursor", cursor)
    rtplot(["rtplot", "defect=none", "profit=yes", "fwhm=5"] + pdat.RTPLOT_ARGS)
    out = capsys.readouterr().out
    assert "Target 1 selected" in out
    assert "target selection finished" in out
    assert "1 targets selected" in out
    assert out.count("targ 1:") == 3  # fitted in every frame
    assert "stopped" not in out
    assert out.count("ccd 1:") == 3  # every frame shown
    win = client._inprocess[False].dispatcher.windows["rtplot: images"]
    assert not win.closed
    assert len(win.image_panels) == 2


# The plot server and hplotserver


@needs_qt
def test_hplotserver_no_server(server_dir):
    # each action with no plot server running; the action goes back to
    # 'status' each time, which gives the log's location regardless
    from hipercam.plotting.qt import client
    from hipercam.scripts.hplotserver import hplotserver

    def run(*args):
        with mock.patch("builtins.print") as printed:
            hplotserver(["hplotserver", *args])
        return [" ".join(map(str, c.args)) for c in printed.call_args_list]

    logfile = client.server_files()[3]
    assert run("stop") == ["no plot server running"]
    for args in (["\\"], ["status"]):
        assert run(*args) == ["no plot server running", f"log: {logfile}"]
    assert run("log", "5") == [f"no plot server log ({logfile})"]

    # nlines from the end, or 0 for all of them
    with open(logfile, "w") as fout:
        fout.writelines(f"line {n}\n" for n in range(30))
    out = run("log", "5")
    assert out[1] == "last 5 of 30 lines:\n"
    assert out[2] == "".join(f"line {n}\n" for n in range(25, 30))
    assert run("log", "0")[1] == "all 30 lines:\n"
    assert run("log", "40")[1] == "all 30 lines:\n"


@needs_qt
def test_server(workdir, server_dir, monkeypatch):
    import hipercam
    import hipercam.plotting.qt.client as client
    from hipercam.scripts.hplotserver import hplotserver

    monkeypatch.setattr(client, "_socket", None)
    try:
        fig = plotting.open_figure("test", (6, 4), backend="pyqtgraph")
        (panel,) = fig.image_panels(["CCD 1"], 1, (0.5, 512.5, 0.5, 384.5))
        ccd = pdat.make_ccd()
        for n in range(10):
            panel.plot_ccd(ccd, "p", (5, 99))
            panel.apertures(pdat.make_ccdaper())
            fig.refresh()
        transport = fig.transport
        assert transport.sync() == ("sync",)
        path = os.path.abspath("server.png")
        assert transport.call(("save", fig.token, path)) == ("saved", path)
        assert os.path.getsize(path) > 10000
        # the window's geometry, for window memory
        width, height, xpos, ypos = fig.geometry()
        assert (width, height) == pytest.approx((6, 4), abs=0.02)
        assert isinstance(xpos, int)
        fig.close()
        # a second figure re-uses the server and the window
        fig = plotting.open_figure("test", backend="pyqtgraph")
        assert fig.transport is transport
        fig.close()

        # once the server has reported the panel's scale, large images are
        # sent sampled; closing sends the last one in full
        fig = plotting.open_figure("test", (4, 3), backend="pyqtgraph")
        (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
        big = pdat.make_fullframe_ccd()
        deadline = time.monotonic() + 10
        while panel._scale == (None, None) and time.monotonic() < deadline:
            time.sleep(0.05)
        assert panel._scale[0] is not None
        panel.show_ccd(big, 0.0, 3000.0)
        assert panel._steps is not None
        assert all(max(step) > 1 for step in panel._steps)
        before = transport.call(("stats",))[1]["resamples"]

        # hplotserver reports the server and the window in use
        info = client.server_status()
        assert info["compatible"]
        assert info["version"] == hipercam.__version__
        assert {"title": "test", "in_use": True} in info["windows"]
        with mock.patch("builtins.print") as printed:
            hplotserver(["hplotserver", "status"])
        out = [" ".join(map(str, c.args)) for c in printed.call_args_list]
        assert f"process {info['pid']}" in out[0]
        assert "  test (a command is plotting in it)" in out
        fig.close()
        assert panel._steps is None
        assert transport.call(("stats",))[1]["resamples"] == before + 1
    finally:
        # the transport is given up before the server stops, so that its
        # reader thread does not report the server lost
        if client._socket is not None:
            client._socket.alive = False
        assert client.stop_server()
