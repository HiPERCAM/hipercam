"""
Tests of hipercam.plotting.mpl, on matplotlib's Agg backend: the matplotlib
plotting of the interactive tools (hplot, setaper, ...), and the matplotlib
backend of hipercam.plotting, beyond the tests it shares with the other
backends (backends_test.py). Agg shows no windows, so tests of the
backend's cursor and keys make a figure behave as if it did, and send it
matplotlib's events.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.backend_bases import CloseEvent, KeyEvent, MouseEvent

from hipercam import plotting
from hipercam.plotting import mpl, primitives, PanelSpec
from hipercam.plotting.mpl import backend as mplb
from hipercam.plotting.scaling import intensity_limits
from hipercam.plotting.style import LineStyle, Params, Symbol
from hipercam.tests.plotting import data as pdat


@pytest.mark.parametrize(
    "iset, ilim, region",
    [
        ("d", (1.0, 2.0), None),
        ("d", None, None),
        ("p", (5.0, 95.0), (10, 200, 10, 150)),
        ("p", None, None),
        ("a", None, None),
    ],
)
def test_plot_frame_limits(iset, ilim, region):
    # the frame passes its (iset, ilim, region) on to intensity_limits
    mccd = pdat.make_mccd()
    ccd = mccd["1"]
    expect = {
        "d": ilim or (0.0, 1000.0),
        "p": intensity_limits(ccd, "p", (5, 95), region),
        "a": (ccd.min(), ccd.max()),
    }[iset]
    fig, axs = mpl.plot_frame(mccd, "1", iset=iset, ilim=ilim, region=region)
    try:
        assert axs["1"].images[0].get_clim() == expect
    finally:
        plt.close(fig)


def test_store_window(workdir, stored_defaults):
    # the Agg backend cannot tell the position, so only the size is stored
    fig = plt.figure(figsize=(4, 3))
    try:
        assert mpl.store_window(fig, "cmd", [], "fw") == (4.0, 3.0, 0, 0)
    finally:
        plt.close(fig)
    assert stored_defaults("cmd", ["fwwidth", "fwheight"]) == [4.0, 3.0]


def test_plot_profile_fit():
    # Pfit has no drawing code; matplotlib draws it with plot_profile_fit
    from hipercam.fitting import Pfit

    assert not hasattr(Pfit, "plot")
    pfit = Pfit("1", "E", 100.0, 120.0, 11.0, 6.0, 5.0)
    fig, ax = plt.subplots()
    try:
        dot, circ, sbox = mpl.plot_profile_fit(ax, pfit)
        assert tuple(dot.get_xydata()[0]) == (100.0, 120.0)
        assert (circ.center, circ.radius) == ((100.0, 120.0), 6.0)
        assert list(sbox.get_xdata()) == [89.0, 111.0, 111.0, 89.0, 89.0]
    finally:
        plt.close(fig)


def test_apertures_and_defects():
    # the interactive tools draw apertures and defects from the same
    # primitives as every backend, one list of artists per label, which they
    # remove when it changes
    from matplotlib.text import Annotation

    from hipercam.plotting import overlays

    ccdaper, ccddefect = pdat.make_ccdaper(), pdat.make_ccddefect()
    fig, ax = plt.subplots()
    try:
        apers = mpl.plot_ccd_apertures(ax, ccdaper)
        assert list(apers) == list(ccdaper)
        for key, aper in ccdaper.items():
            assert len(apers[key]) == len(overlays.aperture(aper, key, ccdaper))
        dfcts = mpl.plot_ccd_defects(ax, ccddefect)
        assert list(dfcts) == list(ccddefect)
        assert all(len(artists) == 1 for artists in dfcts.values())

        # aperture labels and hot pixels on a box
        (label,) = [a for a in apers["1"] if isinstance(a, Annotation)]
        assert label.get_bbox_patch().get_alpha() == Params["text.box.alpha"]
        assert tuple(label.get_bbox_patch().get_facecolor()[:3]) == Params["text.box.col"]
        assert dfcts["5"][0].get_bbox_patch() is not None

        nartists = len(ax.get_children())
        for artist in apers.pop("1"):
            artist.remove()
        assert len(ax.get_children()) == nartists - len(overlays.aperture(ccdaper["1"], "1"))
        assert mpl.plot_ccd_apertures(ax, None) == mpl.plot_ccd_defects(ax, None) == {}
    finally:
        plt.close(fig)


def test_hplot(workdir):
    from hipercam.scripts.hplot import hplot

    pdat.make_mccd().write("syn.hcm")
    hplot(["hplot", "syn", "plotfile=syn.png", "ccd=0", "nx=2", "msub=yes",
           "iset=p", "plo=5", "phi=99", "xlo=0.5", "xhi=512.5", "ylo=0.5",
           "yhi=384.5"])
    assert os.path.getsize("syn.png") > 10000


# The matplotlib backend


def open_mpl(title, *args, **kwargs):
    return plotting.open_figure(title, *args, backend="matplotlib", **kwargs)


def draws(fig):
    """A list that gains an entry each time the figure is drawn in full."""
    full = []
    fig.fig.canvas.mpl_connect("draw_event", full.append)
    return full


def pretend_window(fig, *events):
    """Makes a figure behave as if it had a window; when it next waits for
    events (its cursor), it gets 'events', each a function of the canvas
    returning a matplotlib event."""
    fig.interactive = True
    canvas = fig.fig.canvas

    def wait(timeout=0):
        for event in events:
            event = event(canvas)
            canvas.callbacks.process(event.name, event)

    canvas.start_event_loop = wait


def key(panel, x, y, k):
    """A key 'k' pressed at (x, y) in image panel 'panel' (None: outside
    the axes)."""

    def make(canvas):
        if panel is None:
            px, py = 1, 1
        else:
            px, py = canvas.figure.axes[panel].transData.transform((x, y))
        return KeyEvent("key_press_event", canvas, k, px, py)

    return make


def click(panel, x, y, button):
    def make(canvas):
        px, py = canvas.figure.axes[panel].transData.transform((x, y))
        return MouseEvent("button_press_event", canvas, px, py, button)

    return make


def test_symbols_and_line_styles():
    # every symbol and line style has a matplotlib equivalent, and every
    # primitive is drawn, without changing the axes' data limits
    from hipercam.plotting.mpl import draw

    assert set(draw.MPL_SYMBOLS) == set(Symbol)
    assert set(draw.MPL_LINE_STYLES) == set(LineStyle)
    fig, ax = plt.subplots()
    try:
        limits = ax.dataLim.frozen()
        artists = mpl.plot_primitives(ax, [
            primitives.Polyline([0, 100], [0, 50], ls=LineStyle.DOTTED),
            primitives.Circle(10, 20, 300, ls=LineStyle.DOT_DASH),
            primitives.Arrow(1, 2, 30, 40),
            primitives.Markers([1, 2], [3, 4], Symbol.OPEN_TRIANGLE),
            primitives.Text(5, 6, "label", fjust=1.3, bold=True),
        ], animated=True)
        assert len(artists) == 5
        assert all(artist.get_animated() for artist in artists)
        assert artists[3].get_markerfacecolor() == "none"
        assert np.array_equal(ax.dataLim.get_points(), limits.get_points())
    finally:
        plt.close(fig)


@pytest.mark.parametrize("ext", ["png", "pdf", "svg", "ps"])
def test_files(workdir, ext):
    # a file of any type matplotlib writes, written when the figure closes,
    # without a window
    for name in ("images", "lightcurves"):
        plotfile = f"{name}.{ext}"
        (fig,) = pdat.SCENARIOS[name]("matplotlib", plotfile)
        assert not fig.interactive and not os.path.exists(plotfile)
        assert fig.fig.get_label() not in plt.get_figlabels()
        fig.close()
        assert os.path.getsize(plotfile) > 1000


def test_file_type():
    # an unknown file type is an error when the figure is opened
    with pytest.raises(ValueError, match="cannot write"):
        open_mpl("t", plotfile="plot.xyz")
    # auto sends every file to matplotlib, including types the Qt backend
    # can write
    for plotfile in ("plot.pdf", "plot.png"):
        fig = plotting.open_figure("t", plotfile=plotfile, backend="auto")
        assert isinstance(fig, mplb.MplFigure)


def test_without_windows(workdir):
    # with Agg, figures draw but are not interactive: no geometry, no keys,
    # the cursor answers 'q' and hold returns at once
    fig = open_mpl("no window", (5, 4))
    assert plt.fignum_exists(fig.fig.number)
    assert fig.fig.get_label() == "no window"
    assert tuple(fig.fig.get_size_inches()) == (5, 4)
    assert not (fig.interactive or fig.live_events)
    (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
    assert fig.geometry() is None
    assert fig.events() == []
    assert fig.cursor(10, 20) == (0, 10, 20, "q")
    assert panel.cursor(10, 20) == (10, 20, "q")
    fig.hold()
    fig.close()
    assert not plt.fignum_exists(fig.fig.number)
    assert not fig.is_open
    # the size, else default_size
    fig = open_mpl("default size", default_size=(7, 3))
    assert tuple(fig.fig.get_size_inches()) == (7, 3)
    fig.close()


def test_blitting(workdir):
    # points appended are drawn by themselves, over what is shown; other
    # changes within the panels are drawn over the saved background; the
    # figure is drawn in full only when axes change
    fig = open_mpl("blitting")
    (panel,) = fig.xy_panels([PanelSpec("y", 0, 10, 0, 1)], "x")
    series = panel.series("red", "black")
    full, restored = draws(fig), []
    canvas = fig.fig.canvas
    restore = canvas.restore_region
    canvas.restore_region = lambda *args: restored.append(1) or restore(*args)
    fig.refresh()
    assert len(full) == 1
    for n in range(5):
        series.append([n], [0.5], [0.1], Symbol.CROSS if n == 2 else Symbol.FILLED_CIRCLE)
        fig.refresh()
        assert series._ndrawn == n + 1
        assert len(series._new_lines[Symbol.FILLED_CIRCLE].get_xdata()) == (n != 2)
    assert (len(full), len(restored)) == (1, 0)
    # the series' own artists get all the points when the panel is redrawn
    assert len(series._lines) == 0
    panel.draw([primitives.Text(1, 0.5, "1")])
    fig.refresh()
    assert (len(full), len(restored)) == (1, 1)
    assert len(series._lines[Symbol.FILLED_CIRCLE].get_xdata()) == 4
    assert len(series._lines[Symbol.CROSS].get_xdata()) == 1
    assert len(series._errors.get_segments()) == 5
    # trimming points that are shown erases them
    series.trim(1)
    fig.refresh()
    assert len(restored) == 2
    assert len(series._lines[Symbol.FILLED_CIRCLE].get_xdata()) == 3
    panel.set_limits(y2=2)
    fig.refresh()
    assert (len(full), len(restored)) == (2, 2)

    # images: a new window layout needs a full draw, new data does not
    imfig = open_mpl("blitting images")
    (impanel,) = imfig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
    mccd = pdat.make_mccd()
    full = draws(imfig)
    for n in range(3):
        impanel.show_ccd(mccd["1"], 0, 100 + n)
        imfig.refresh()
    assert len(full) == 1
    impanel.show_ccd(pdat.make_ccd(pdat.SMALL_WINDOWS[:1]), 0, 100)
    imfig.refresh()
    assert len(full) == 2
    fig.close()
    imfig.close()


def test_images(workdir):
    # reversed limits reverse the colour map; a new image removes the
    # overlays and, for a new window layout, the old windows
    fig = open_mpl("images")
    (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5), cmap="viridis")
    ax = panel.ax
    mccd = pdat.make_mccd()
    panel.show_ccd(mccd["1"], 200, 100)
    images = ax.get_images()
    assert len(images) == 2
    assert images[0].cmap.name == "viridis_r" and images[0].get_clim() == (100, 200)
    panel.show_ccd(mccd["1"], 100, 200)
    assert ax.get_images() == images and images[0].cmap.name == "viridis"
    panel.apertures(pdat.make_ccdaper())
    assert panel._overlays and all(a in ax.get_children() for a in panel._overlays)
    overlays = panel._overlays
    panel.show_ccd(pdat.make_ccd(pdat.SMALL_WINDOWS[:1]), 100, 200)
    assert len(ax.get_images()) == 1 and ax.get_images()[0] not in images
    assert panel._overlays == [] and not any(a in ax.get_children() for a in overlays)
    with pytest.raises(ValueError):
        fig.image_panels(["1"], 1, (0, 1, 0, 1), cmap="no-such-map")
    fig.close()


def test_pan_stack(workdir):
    # each panel of a stack pans itself; panning all of them pans the stack
    # once, not once per panel
    fig = open_mpl("pan stack")
    top, bottom = fig.xy_panels([PanelSpec("a", 0, 10, 0, 1), PanelSpec("b", 0, 10, 0, 1)])
    for panel in (top, bottom):
        panel.pan(5)
    for panel in (top, bottom):
        assert panel.ax.get_xlim() == (5.0, 15.0)
        assert panel.limits[:2] == [5.0, 15.0]
    # limits set (or zooming) in one panel still move the stack
    top.set_limits(7, 17)
    assert bottom.ax.get_xlim() == (7.0, 17.0)
    fig.close()


def test_cursor(workdir):
    # keys and clicks over the panels the cursor waits in end it; a key
    # elsewhere ends it at the last position over one of them, and the
    # window closing with 'q'
    fig = open_mpl("cursor")
    panels = fig.image_panels(["1", "2"], 2, (0.5, 100.5, 0.5, 50.5))
    pretend_window(fig, click(1, 20, 30, 3))
    assert fig.cursor(1, 1) == (1, pytest.approx(20), pytest.approx(30), "right")
    pretend_window(fig, key(None, 0, 0, "a"))
    assert fig.cursor(1, 2, 1) == (1, 1, 2, "a")
    # a panel's own cursor ignores the other panels; shift, ctrl ... alone
    # are not keys
    pretend_window(fig, click(0, 5, 6, 1), key(0, 5, 6, "shift"), key(1, 7, 8, "b"))
    assert panels[1].cursor(1, 1) == (pytest.approx(7), pytest.approx(8), "b")
    pretend_window(fig, lambda canvas: CloseEvent("close_event", canvas))
    assert fig.cursor(3, 4, 1) == (1, 3, 4, "q")
    assert not fig.is_open
    # its geometry when closed (Agg cannot tell the position)
    width, height = fig.fig.get_size_inches()
    assert fig.geometry() == (width, height, None, None)
    assert fig.cursor(3, 4) == (0, 3, 4, "q")
    fig.close()
    assert fig.geometry() == (width, height, None, None)


def test_hold_ctrl_c(workdir, monkeypatch, capsys):
    # ctrl-C while waiting for the windows to be closed closes them, rather
    # than ending the program with a traceback; their geometry is kept
    fig = open_mpl("hold")
    fig.image_panels(["1"], 1, (0.5, 100.5, 0.5, 50.5))
    fig.interactive = True

    def show():
        raise KeyboardInterrupt

    monkeypatch.setattr(plt, "show", show)
    fig.hold()
    assert "Close the plot windows" in capsys.readouterr().out
    assert not plt.fignum_exists(fig.fig.number)
    assert not fig.is_open and fig.geometry() is not None
    fig.close()


def test_events(workdir):
    # single characters typed over image panels while no cursor waits
    fig = open_mpl("events")
    fig.image_panels(["1", "2"], 2, (0.5, 100.5, 0.5, 50.5))
    fig.refresh()
    fig.interactive = True
    assert fig.live_events
    canvas = fig.fig.canvas
    for make in (key(1, 20, 30, " "), key(None, 0, 0, "x"), key(0, 5, 6, "ctrl+x"),
                 key(0, 5, 6, "z")):
        event = make(canvas)
        canvas.callbacks.process(event.name, event)
    events = fig.events()
    assert [(pid, k) for pid, x, y, k in events] == [(1, " "), (0, "z")]
    assert events[0][1:3] == pytest.approx((20, 30))
    assert fig.events() == []
    fig.close()


def test_no_matplotlib_keys(workdir):
    # matplotlib's own keys ('q' closing the window ...) are switched off
    fig = open_mpl("keys")
    fig.image_panels(["1"], 1, (0.5, 100.5, 0.5, 50.5))
    fig.refresh()
    canvas = fig.fig.canvas
    event = key(0, 5, 5, "q")(canvas)
    canvas.callbacks.process(event.name, event)
    assert fig.is_open and plt.fignum_exists(fig.fig.number)
    fig.close()


def test_rtplot(workdir, monkeypatch):
    from hipercam.scripts.rtplot import rtplot

    monkeypatch.setenv("HIPERCAM_PLOT_BACKEND", "matplotlib")
    pdat.write_frames()
    rtplot(["rtplot", "defect=none", "profit=no"] + pdat.RTPLOT_ARGS)
    assert plt.get_figlabels() == []
