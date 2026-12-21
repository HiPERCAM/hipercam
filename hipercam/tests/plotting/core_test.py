"""
Tests of the parts of hipercam.plotting that need no display: the API's
choice of backend, style, layout, overlays, scaling, buffers and window
memory, and reduce's and rtplot's plotting logic run with the null backend.
"""

import importlib
import os
import subprocess
import sys
import warnings
from unittest import mock

import numpy as np
import pytest

from hipercam import plotting
from hipercam.plotting import overlays, primitives, PanelSpec
from hipercam.plotting.buffers import SeriesData
from hipercam.plotting.layout import grid_shape, grid_position
from hipercam.plotting.scaling import ccd_image, ccd_levels, intensity_limits, level_scale
from hipercam.plotting.style import COLOURS, Params, Symbol, LineStyle, rgb
from hipercam.tests.plotting import data as pdat


def have(module):
    try:
        importlib.import_module(module)
        return True
    except Exception:
        return False


# Importing


def test_import_loads_no_qt():
    # importing hipercam.plotting loads no Qt; backends load when used.
    # (It does load pyplot, through hipercam.scripts, until 'import
    # hipercam' stops importing every script.)
    code = (
        "import sys, hipercam.plotting; "
        "print(sorted(m for m in sys.modules "
        "if m.split('.')[0] in ('pyqtgraph', 'PySide6', 'PyQt5', 'PyQt6')))"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, check=True).stdout
    assert out.strip() == "[]"


# How open_figure picks a backend


@pytest.fixture
def opened(monkeypatch):
    """Records the backend and arguments of each figure that open_figure
    opens, in place of the backends' factories."""
    from hipercam.plotting.backends.null import NullFigure

    calls = []

    def factory(name):
        def make(title, geometry, plotfile, default_size):
            calls.append((name, title, geometry, plotfile, default_size))
            return NullFigure()

        return make

    monkeypatch.setenv("HIPERCAM_PLOT_BACKEND", "")
    monkeypatch.setattr(plotting, "_load_backend", factory)
    return calls


def test_file_type():
    assert plotting.file_type("a/b.c/plot.PNG") == "png"
    with pytest.raises(ValueError):
        plotting.file_type("plot")


def test_backend_auto(opened):
    plotting.open_figure("t")
    assert opened[-1][0] == plotting.DEFAULT_BACKEND
    # auto draws every file with matplotlib, including the types the default
    # backend can write
    for plotfile in ("p.png", "p.svg", "p.pdf"):
        plotting.open_figure("t", plotfile=plotfile)
        assert opened[-1][0] == plotting.FILE_BACKEND == "matplotlib"
        assert opened[-1][3] == plotfile


@pytest.mark.parametrize("backend", ["pyqtgraph", "pgplot", "null"])
def test_files_by_name(opened, backend):
    # a backend asked for by name draws the file itself
    plotting.open_figure("t", plotfile="p.png", backend=backend)
    assert opened[-1][0] == backend


def test_backend_choice(opened, monkeypatch):
    plotting.open_figure("t", backend="null")
    assert opened[-1][0] == "null"
    monkeypatch.setenv("HIPERCAM_PLOT_BACKEND", "PGPLOT")
    plotting.open_figure("t")
    assert opened[-1][0] == "pgplot"
    # an explicit backend beats the environment
    plotting.open_figure("t", backend="null")
    assert opened[-1][0] == "null"
    # short names
    for alias, name in (("qt", "pyqtgraph"), ("MPL", "matplotlib"), ("pgp", "pgplot")):
        plotting.open_figure("t", backend=alias)
        assert opened[-1][0] == name
    monkeypatch.setenv("HIPERCAM_PLOT_BACKEND", "mpl")
    plotting.open_figure("t")
    assert opened[-1][0] == "matplotlib"


def test_bad_arguments(opened):
    with pytest.raises(ValueError, match=r"matplotlib \(mpl\)"):
        plotting.open_figure("t", backend="no-such-backend")
    with pytest.raises(ValueError):
        plotting.open_figure("")


def test_geometry(opened):
    plotting.open_figure("hello", (5, 4), "p.png", default_size=(6, 3))
    assert opened[-1][1:] == ("hello", (5.0, 4.0, None, None), "p.png", (6.0, 3.0))
    # width without height is ignored
    plotting.open_figure("hello", (5, 0))
    assert opened[-1][2] == (0.0, 0.0, None, None)
    plotting.open_figure("hello")
    assert opened[-1][2:4] == ((0.0, 0.0, None, None), None)
    # positions, both or neither
    plotting.open_figure("hello", (5, 4, 100.4, 50))
    assert opened[-1][2] == (5.0, 4.0, 100, 50)
    plotting.open_figure("hello", (0, 0, 100, None))
    assert opened[-1][2] == (0.0, 0.0, None, None)
    with pytest.raises(ValueError):
        plotting.open_figure("hello", (5, 4, 100))


@pytest.mark.parametrize("error", [plotting.BackendNotInstalled, ImportError])
def test_backend_fallback(opened, monkeypatch, error):
    # the default backend not installed (BackendNotInstalled), which needs no
    # warning, or installed but failing to load (ImportError), which does
    factory = plotting._load_backend

    def load(name):
        if name == plotting.DEFAULT_BACKEND:
            raise error("not here")
        return factory(name)

    monkeypatch.setattr(plotting, "_load_backend", load)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        plotting.open_figure("t")
        assert opened[-1][0] == plotting.FALLBACK_BACKEND
    assert len(caught) == (0 if error is plotting.BackendNotInstalled else 1)
    # no fallback if the backend was asked for explicitly
    with pytest.raises(error):
        plotting.open_figure("t", backend=plotting.DEFAULT_BACKEND)


def test_missing_modules(monkeypatch):
    # what a backend needs is looked for before it is loaded
    assert plotting.missing_modules("matplotlib") == []
    monkeypatch.setitem(plotting._NEEDS, "pyqtgraph", (
        ("hipercam_no_such_module",), ("numpy",), ("hipercam_no_a", "hipercam_no_b"),
    ))
    assert plotting.missing_modules("pyqtgraph") == [
        "hipercam_no_such_module", "hipercam_no_a or hipercam_no_b"
    ]
    with pytest.raises(plotting.BackendNotInstalled, match=r"hipercam\[qt\]"):
        plotting._load_backend("pyqtgraph")
    # which open_figure reports for a backend asked for by name
    with pytest.raises(plotting.BackendNotInstalled, match="hipercam_no_such_module"):
        plotting.open_figure("t", backend="qt")


def test_hplotserver_without_qt(workdir, monkeypatch, capsys):
    from hipercam.scripts.hplotserver import hplotserver

    monkeypatch.setitem(plotting._NEEDS, "pyqtgraph", (("hipercam_no_such_module",),))
    hplotserver(["hplotserver", "status"])
    out = capsys.readouterr().out
    assert "not installed" in out and "hipercam[qt]" in out


def test_backends_exist():
    # every backend's factory is where _BACKENDS says
    needs = {"pgplot": "trm.pgplot", "pyqtgraph": "pyqtgraph"}
    for name, target in plotting._BACKENDS.items():
        if name in needs and not have(needs[name]):
            continue
        module, attr = target.split(":")
        assert callable(getattr(importlib.import_module(module), attr))


# Style and layout


def test_rgb():
    # hipercam's own colours take precedence over matplotlib's
    assert rgb("blue") == COLOURS["blue"]
    assert rgb("pink") != (1.0, 0.7529411764705882, 0.796078431372549)
    with pytest.raises(ValueError):
        rgb(2)
    with pytest.raises(ValueError):
        rgb("nonsense")
    # every colour in the style table is one
    for key, value in Params.items():
        if key.endswith(".col"):
            assert len(rgb(value)) == 3
    assert rgb((0.1, 0.2, 0.3)) == (0.1, 0.2, 0.3)
    # names from reduce files, as ctrans passes them on
    assert rgb("tab:blue") == (0.12156862745098039, 0.4666666666666667, 0.7058823529411765)


def test_font_scale():
    # HIPERCAM_PLOT_FSCALE scales the font sizes only
    code = (
        "from hipercam.plotting.style import Params; "
        "print({k: v for k, v in Params.items() if isinstance(v, (int, float))})"
    )
    env = dict(os.environ, HIPERCAM_PLOT_FSCALE="2")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, check=True, env=env).stdout
    scaled = eval(out)
    assert any(k.endswith(".fs") for k in scaled)
    for key, value in scaled.items():
        factor = 2 if key.endswith(".fs") else 1
        assert value == pytest.approx(factor * Params[key]), key


def test_grid():
    assert grid_shape(5, 2) == (2, 3)
    assert grid_shape(4, 2) == (2, 2)
    assert grid_shape(1, 3) == (3, 1)
    assert [grid_position(i, 2) for i in range(4)] == [(0, 0), (1, 0), (0, 1), (1, 1)]


# Overlays


def test_target_aperture():
    ca = pdat.make_ccdaper()
    prims = overlays.aperture(ca["1"], "1", ca)
    circles = [p for p in prims if isinstance(p, primitives.Circle)]
    # target, 2 sky, 1 mask, 1 extra
    assert len(circles) == 5
    assert circles[0].col == Params["aper.target.col"]
    assert circles[1].col == Params["aper.sky.col"]
    assert circles[0].lw == Params["aper.lw"]
    dashed = [p for p in prims if getattr(p, "ls", 1) == LineStyle.DASHED]
    assert len(dashed) == 4
    (text,) = [p for p in prims if isinstance(p, primitives.Text)]
    assert (text.x, text.y, text.fjust) == (80.0 - 15.0, 60.0 - 15.0, 1.0)
    assert (text.fs, text.bold, text.box) == (Params["aper.label.fs"], True, True)


def test_reference_aperture():
    ca = pdat.make_ccdaper()
    prims = overlays.aperture(ca["2"], "2", ca)
    circles = [p for p in prims if isinstance(p, primitives.Circle)]
    assert all(c.col == Params["aper.reference.col"] for c in circles)


def test_link():
    ca = pdat.make_ccdaper()
    prims = overlays.aperture(ca["3"], "3", ca)
    (arrow,) = [p for p in prims if isinstance(p, primitives.Arrow)]
    a3, a2 = ca["3"], ca["2"]
    d = np.hypot(a2.x - a3.x, a2.y - a3.y)
    ux, uy = (a2.x - a3.x) / d, (a2.y - a3.y) / d
    assert arrow.x1 == pytest.approx(a3.x + a3.rtarg * ux)
    assert arrow.y1 == pytest.approx(a3.y + a3.rtarg * uy)
    assert arrow.x2 == pytest.approx(a2.x - a2.rtarg * ux)
    assert arrow.y2 == pytest.approx(a2.y - a2.rtarg * uy)
    with pytest.raises(ValueError):
        overlays.aperture(ca["3"], "3", None)


def test_defects():
    prims = overlays.ccd_defects(pdat.make_ccddefect())
    markers = [p for p in prims if isinstance(p, primitives.Markers)]
    assert sorted(len(m.x) for m in markers) == [1, 1]
    assert sorted(m.ms for m in markers) == [
        Params["defect.point.moderate.ms"], Params["defect.point.severe.ms"]
    ]
    lines = [p for p in prims if isinstance(p, primitives.Polyline)]
    assert sorted(p.ls for p in lines) == [LineStyle.SOLID, LineStyle.DASHED]
    texts = sorted((p.text, p.box) for p in prims if isinstance(p, primitives.Text))
    assert texts == [("12", True), ("46", True)]


def test_compo_dash_dot():
    aper = pdat.make_ccdaper()["2"].copy()
    aper.compo = True
    circles = [p for p in overlays.aperture(aper) if isinstance(p, primitives.Circle)]
    assert all(c.ls == LineStyle.DOT_DASH for c in circles)


def test_rect():
    r = primitives.rect(1, 2, 3, 4, col="green")
    assert r.col == "green"
    assert list(r.x) == [1, 2, 2, 1, 1]
    assert list(r.y) == [3, 3, 4, 4, 3]


# Window memory


def test_window_geometry():
    from hipercam.plotting.memory import window_geometry

    # positions 0, 0 (the parameters' defaults) are left to the window manager
    assert window_geometry(5, 4, 0, 0) == (5, 4, None, None)
    assert window_geometry(5, 4, 0, 10) == (5, 4, 0, 10)


def test_store_geometry(workdir, stored_defaults):
    from hipercam.cline import Cline
    from hipercam.plotting.memory import store_geometry

    names = ["imwidth", "imheight", "imxpos", "imypos"]
    with Cline("HIPERCAM_ENV", ".hipercam", "cmd", []) as cl:
        cl.register("other", Cline.LOCAL, Cline.HIDE)
        cl.set_default("other", "kept")
    assert store_geometry("cmd", [], "im", (5.5, 4, 120, 80)) == (5.5, 4, 120, 80)
    assert stored_defaults("cmd", names) == [5.5, 4.0, 120, 80]
    # an unknown position keeps the stored one
    assert store_geometry("cmd", [], "im", (6, 3, None, None)) == (6, 3, 120, 80)
    assert stored_defaults("cmd", names) == [6.0, 3.0, 120, 80]
    # other defaults are kept
    assert stored_defaults("cmd", ["other"]) == ["kept"]
    # none stored yet: 0, 0
    assert store_geometry("new", [], "fw", (6, 3, None, None)) == (6, 3, 0, 0)


def test_remember(workdir, stored_defaults):
    from hipercam.cline import ClineError
    from hipercam.plotting.memory import remember

    class Fig:
        def __init__(self, geometry):
            self._geometry = geometry

        def geometry(self):
            return self._geometry

    remember({"lc": Fig((7, 5, 10, 20)), "im": Fig(None)}, "cmd", [])
    assert stored_defaults("cmd", ["lcwidth", "lcxpos"]) == [7.0, 10]
    # a window that cannot tell its geometry stores nothing
    with pytest.raises(ClineError):
        stored_defaults("cmd", ["imwidth"])


# Scaling


def test_scaling_modes():
    ccd = pdat.make_ccd()
    assert intensity_limits(ccd, "d", (1, 2)) == (1, 2)
    assert intensity_limits(ccd, "d") == (0.0, 1000.0)
    assert intensity_limits(ccd, "p") == intensity_limits(ccd, "p", (5, 95))
    assert intensity_limits(ccd, "a") == (ccd.min(), ccd.max())
    vmin, vmax = intensity_limits(ccd, "p", (5, 95))
    assert vmin < vmax
    with pytest.raises(ValueError):
        intensity_limits(ccd, "z")


def test_swapped_region():
    ccd = pdat.make_ccd()
    a = intensity_limits(ccd, "p", (5, 95), (10, 200, 10, 150))
    b = intensity_limits(ccd, "p", (5, 95), (200, 10, 150, 10))
    assert a == b
    assert a != intensity_limits(ccd, "p", (5, 95))


def test_ccd_image():
    ccd = pdat.make_ccd()
    img = ccd_image(ccd)
    assert [w.label for w in img.windows] == ["E1", "F1"]
    assert img.windows[1].extent == (280.5, 480.5, 200.5, 360.5)
    assert img.windows[0].data is ccd["E1"].data
    copy = ccd_image(ccd, copy=True)
    assert copy.windows[0].data is not ccd["E1"].data
    assert img.signature() == copy.signature()


def test_ccd_levels():
    ccd = pdat.make_ccd()
    vmin, vmax = intensity_limits(ccd, "p", (5, 95))
    img = ccd_levels(ccd, vmin, vmax)
    assert img.signature()[:2] == ccd_image(ccd).signature()[:2]
    lo, scale = level_scale(vmin, vmax)
    for wimg, wind in zip(img.windows, ccd.values()):
        assert wimg.data.dtype == np.uint8
        assert wimg.data.shape == wind.data.shape
        assert wimg.extent == wind.extent()
        ref = np.clip((wind.data.astype(np.float32) - lo) * scale, 0, 255)
        assert np.abs(wimg.data - ref.astype(np.uint8).astype(int)).max() <= 1
    # no limits (None) and equal limits do not fail
    ccd_levels(ccd, None, None)
    ccd_levels(ccd, 3.0, 3.0)


def test_level_scale():
    assert level_scale(0.0, 255.0) == (0.0, 1.0)
    assert level_scale(None, 5.0) == (0.0, 255.0)
    assert level_scale(2.0, 2.0) == (2.0, 255.0)
    assert level_scale(10.0, 5.0) == (10.0, -51.0)


# Light curve buffers


def test_series_append_trim():
    d = SeriesData(capacity=2)
    d.append(np.arange(5.0), np.arange(5.0) * 2, 0.1, Symbol.FILLED_CIRCLE)
    d.append([5.0, 6.0], [10.0, 12.0], [0.1, 0.2], [Symbol.CROSS, Symbol.CROSS])
    assert len(d) == 7
    assert d.monotonic
    assert list(d.symb[-2:]) == [Symbol.CROSS, Symbol.CROSS]
    d.trim(2.5)
    assert list(d.t) == [3.0, 4.0, 5.0, 6.0]
    assert list(d.f) == [6.0, 8.0, 10.0, 12.0]
    assert d.visible_slice(4.0, 4.5) == slice(0, 3)
    assert d.ntrimmed == 3
    d.set([1.0], [1.0], 0, Symbol.FILLED_CIRCLE)
    assert d.ntrimmed == 0


def test_series_non_monotonic():
    d = SeriesData()
    d.append([1.0, 3.0, 2.0], [1, 2, 3], 0, Symbol.FILLED_CIRCLE)
    assert not d.monotonic
    assert d.visible_slice(0, 1) == slice(0, 3)
    d.trim(2.0)
    assert list(d.t) == [3.0, 2.0]
    d.set([1.0, 2.0], [1, 2], 0, Symbol.FILLED_CIRCLE)
    assert d.monotonic


# The null backend


def test_null_backend():
    fig = plotting.open_figure("test", backend="null")
    panels = fig.image_panels(["1", "2"], 2, (0, 10, 0, 10))
    panels[0].show_ccd(pdat.make_ccd(), 0, 1)
    panels[0].apertures(pdat.make_ccdaper())
    panels[1].defects(pdat.make_ccddefect())
    assert panels[0].cursor(1, 2) == (1, 2, "q")
    (xy,) = fig.xy_panels([PanelSpec("Y", 0, 1, 0, 1)], "X")
    s = xy.series("red", "green")
    s.append([1.0], [2.0], [0.1], [Symbol.FILLED_CIRCLE])
    xy.set_limits(y2=4)
    fig.refresh()
    fig.idle(0)
    fig.close()


# reduce's plots: the light curve axes, independent of any backend


def run_plotter(tkeep, nframes=400, ngroup=1, **kwargs):
    from hipercam.scripts.reduce import ReductionPlotter

    rf = pdat.make_rfile(**kwargs)
    plotter = ReductionPlotter(
        rf, ["1", "2"], 2, None, implot=False, lcplot=True, psfplot=False, tkeep=tkeep,
        backend="null",
    )
    for results in pdat.make_results(nframes, ngroup):
        plotter.update(results)
    return plotter


def test_reduce_time_axis():
    # 400 frames at 2 secs = 13.3 minutes; extend_x = 10. Without tkeep or
    # xrange, from 0, extended by multiples of extend_x
    p = run_plotter(0.0)
    for lim in p.limits.values():
        assert lim[:2] == [0, 20.0]
    latest = p.tlatest
    assert latest == pytest.approx(13.3, abs=0.05)

    # with tkeep, tkeep minutes up to just past the latest point, the window
    # moving in steps of a tenth of its width
    p = run_plotter(5.0)
    for lim in p.limits.values():
        check_window(lim, latest, 5.0)
    # buffers were trimmed to the last 5 minutes (+1 for hysteresis)
    buf = p.buffers["light"][0]
    assert buf.t[-1] - buf.t[0] < 6.0
    # until there are tkeep minutes, from 0 (60 frames = 2 minutes)
    p = run_plotter(5.0, nframes=60)
    assert p.limits["light"][:2] == [0, 5.0]

    # the reduce file's xrange does the same, the smaller of the two winning
    for tkeep, xrange, window in ((0.0, 3.0, 3.0), (5.0, 3.0, 3.0), (2.0, 3.0, 2.0)):
        p = run_plotter(tkeep, xrange=xrange)
        check_window(p.limits["light"], latest, window)


def check_window(lim, latest, window):
    """Checks that the time axis limits are a window of the given width,
    ending within a tenth of it after the latest point, at a multiple of
    the tenth."""
    x1, x2 = lim[:2]
    step = window / 10
    assert x2 - x1 == pytest.approx(window)
    assert latest <= x2 < latest + step
    assert x2 / step == pytest.approx(round(x2 / step))


def test_reduce_magnitudes_inverted():
    p = run_plotter(0.0)
    y1, y2 = p.limits["light"][2:]
    assert y1 > y2
    fs = np.concatenate([np.array(b.f) for b in p.buffers["light"]])
    assert y2 <= fs.min() and fs.max() <= y1


def test_reduce_flux():
    p = run_plotter(0.0, linear=True, position=False, transmission=False, seeing=False)
    assert list(p.panels) == ["light"]
    y1, y2 = p.limits["light"][2:]
    assert y1 < y2


def test_reduce_everything_sent():
    p = run_plotter(0.0, ngroup=3)
    for buffers in p.buffers.values():
        for buf in buffers:
            assert buf.nsent == len(buf.t)
            assert not getattr(buf, "rescaled", False)
    # transmission drops by 30% after 70% of the run, so its normalisation
    # will have been increased at the start
    assert all(100 * b.f[0] / b.fmax <= 110 for b in p.buffers["trans"])


def test_reduce_geometries(monkeypatch):
    red = importlib.import_module("hipercam.scripts.reduce")

    opened = []
    real = plotting.open_figure

    def record(title, geometry=None, plotfile=None, backend=None, **kwargs):
        opened.append((title, geometry))
        return real(title, geometry, plotfile, backend, **kwargs)

    monkeypatch.setattr(red.plotting, "open_figure", record)
    red.ReductionPlotter(
        pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5), backend="null",
        geometries={"lc": (8, 6, 10, 20), "im": (10, 5, None, None)},
    )
    assert sorted(opened) == [
        ("reduce: images", (10, 5, None, None)),
        ("reduce: light curves", (8, 6, 10, 20)),
    ]


def test_reduce_closed_windows(monkeypatch):
    # closed windows are no longer drawn in, though the light curves are
    # still followed, for lcplotfile; a closed image window stops reduce
    from hipercam.plotting.backends.null import NullFigure
    from hipercam.scripts.reduce import ReductionPlotter

    plotter = ReductionPlotter(
        pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5), backend="null"
    )
    assert not plotter.images_closed
    images = mock.Mock()
    monkeypatch.setattr(NullFigure, "is_open", property(lambda self: False))
    monkeypatch.setattr(plotter, "_plot_images", images)
    assert plotter.images_closed
    for results in pdat.make_results(20):
        plotter.update(results, None)
    images.assert_not_called()
    buffers = [buf for bufs in plotter.buffers.values() for buf in bufs]
    assert all(len(buf.t) > 0 and buf.nsent == 0 for buf in buffers)


def mock_image_panels(plotter):
    plotter.impanels = [mock.Mock(**{"plot_ccd.return_value": (0.0, 1.0)})
                        for _ in range(2)]


@pytest.mark.parametrize("plotall", [False, True])
def test_reduce_plotall(plotall):
    # blank frames (nskip > 0) are only shown with plotall, and never with
    # apertures
    from hipercam.scripts.reduce import ReductionPlotter

    plotter = ReductionPlotter(
        pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5),
        lcplot=False, backend="null", plotall=plotall,
    )
    mock_image_panels(plotter)
    pccd = pdat.make_mccd()
    for ccd in pccd.values():
        ccd.head["DSTATUS"] = False
    plotter._plot_images(None, pccd)
    for panel in plotter.impanels:
        assert panel.plot_ccd.called == plotall
        panel.apertures.assert_not_called()


def test_reduce_image_scaling(monkeypatch):
    # the images get iset, ilim and region as given, and msub works on a
    # copy, leaving the frame for the PSF residuals as it was
    from hipercam.scripts.reduce import ReductionPlotter

    region = (0.5, 512.5, 0.5, 384.5)
    plotter = ReductionPlotter(
        pdat.make_rfile(), ["1", "2"], 2, region, lcplot=False, backend="null",
        msub=True, iset="d", ilim=(10.0, 20.0),
    )
    mock_image_panels(plotter)
    monkeypatch.setattr(plotter, "_apertures", lambda *args: None)
    pccd = pdat.make_mccd()
    before = pccd.copy()
    plotter._plot_images([], pccd)
    for panel, cnam in zip(plotter.impanels, ["1", "2"]):
        ccd, iset, ilim, reg = panel.plot_ccd.call_args.args
        assert (iset, ilim, reg) == ("d", (10.0, 20.0), region)
        assert ccd["E1"].median() == pytest.approx(0.0)
        np.testing.assert_array_equal(pccd[cnam]["E1"].data, before[cnam]["E1"].data)


# Profile fits with the read noise estimated from the data (read < 0)


def profit_ccd(peak, offset=0.0, sky=0.0, read=5.0, beta=2.5, fwhm=6.0):
    from hipercam.window import Window, Winhead
    from hipercam.group import Group
    from hipercam.ccd import CCD

    rng = np.random.default_rng(3)
    Y, X = np.mgrid[1:201, 1:201].astype(float)
    alpha = 4 * (2 ** (1 / beta) - 1) / fwhm**2
    d = sky + peak / (1 + alpha * ((X - 100) ** 2 + (Y - 100) ** 2)) ** beta
    d += rng.normal(0, 1, d.shape) * np.sqrt(read**2 + d) + offset
    winds = Group(Window)
    winds["E"] = Window(Winhead(1, 1, 200, 200, 1, 1, "LL"), d.astype(np.float32))
    return CCD(winds, 200, 200)


def profit_message(ccd):
    from hipercam.fitting import Pfit

    pfit = Pfit("1", "E", 100.0, 100.0, 11.0, 6.0, 5.0)
    results, message = pfit.fit(ccd, "m", 6.0, 21.0, 50.0, 1.5, -1.0, 1.0, 4.0)
    assert results is not None
    return message


@pytest.mark.parametrize("peak", [500.0, 30000.0])
def test_profit_bright_star(peak):
    # broad wings fill the fit region: the read noise was once not measured
    message = profit_message(profit_ccd(peak))
    read = float(message.split("read = ")[1].split()[0].rstrip(","))
    assert abs(read - 5.0) < 0.5


def test_profit_offset():
    # data with an un-subtracted bias level: the offset is removed
    message = profit_message(profit_ccd(5000.0, offset=2000.0, sky=100.0))
    corr = float(message.split("bias correction of ")[1].rstrip("."))
    assert abs(corr - 2000.0) < 50.0


# Scripts run with the null backend


@pytest.fixture
def null_backend(workdir, monkeypatch):
    """Scripts plot with the null backend, in a new current directory."""
    monkeypatch.setenv("HIPERCAM_PLOT_BACKEND", "null")
    return workdir


def test_rtplot(null_backend):
    from hipercam.scripts.rtplot import rtplot
    from hipercam import defect

    pdat.write_frames()
    md = defect.MccdDefect()
    md["1"] = pdat.make_ccddefect()
    md.write("syn.dft")
    rtplot(["rtplot", "defect=syn", "profit=no"] + pdat.RTPLOT_ARGS)


def test_rtplot_stops_when_closed(null_backend, capsys):
    # closing the image window stops rtplot after the frame on display
    from hipercam.plotting.backends.null import NullFigure
    from hipercam.scripts.rtplot import rtplot

    pdat.write_frames()
    with mock.patch.object(NullFigure, "is_open", new_callable=mock.PropertyMock,
                           side_effect=[True, False]) as is_open:
        rtplot(["rtplot", "defect=none", "profit=no"] + pdat.RTPLOT_ARGS)
    assert "rtplot stopped: image window closed" in capsys.readouterr().out
    assert is_open.call_count == 2


def test_rtplot_ctrl_c(null_backend, capsys):
    # ctrl-C stops rtplot tidily, without a traceback
    from hipercam.plotting.backends.null import NullImagePanel
    from hipercam.scripts.rtplot import rtplot

    pdat.write_frames()
    with mock.patch.object(NullImagePanel, "show_ccd",
                           side_effect=[None, KeyboardInterrupt]):
        rtplot(["rtplot", "defect=none", "profit=no"] + pdat.RTPLOT_ARGS)
    assert "rtplot stopped (ctrl-C)" in capsys.readouterr().out


def test_nrtplot_alias(null_backend):
    # nrtplot runs rtplot, dropping the parameter rtplot does not have
    nrt = importlib.import_module("hipercam.scripts.nrtplot")

    pdat.write_frames()
    with mock.patch.object(nrt, "rtplot") as rtplot:
        with pytest.warns(FutureWarning):
            nrt.nrtplot(["nrtplot", "hf", "imwidth=5", "imheight=4", "tupdate=0.2",
                         "imxpos=10", "memory=yes", "nxf=3", "cmap=hot"])
    rtplot.assert_called_once_with(
        ["rtplot", "hf", "imwidth=5", "imheight=4", "tupdate=0.2", "imxpos=10",
         "memory=yes", "cmap=hot"]
    )
    with pytest.warns(FutureWarning):
        nrt.nrtplot(["nrtplot", "defect=none", "profit=no", "tupdate=0.2", "memory=no"]
                    + pdat.RTPLOT_ARGS)
