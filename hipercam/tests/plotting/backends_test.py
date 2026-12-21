"""
Tests shared by the backends: the plotting scenarios of data.py drawn by
each backend available (null, Qt offscreen, matplotlib with Agg, and PGPLOT
through a fake pg module), checking that the backends draw the same panels, labels, limits,
images, texts, points and lines (see probes.py), and that the figure's
cursor finds the panel clicked in. The null backend draws nothing, so it
only runs each scenario.
"""

import importlib

import numpy as np
import pytest

from hipercam import plotting
from hipercam.tests.plotting import probes
from hipercam.tests.plotting.data import SCENARIOS, reduce_plotter


def have(module):
    try:
        importlib.import_module(module)
        return True
    except Exception:
        return False


HAVE = {"null": True, "pyqtgraph": have("pyqtgraph"), "pgplot": have("trm.pgplot")}


@pytest.fixture
def backends(workdir, monkeypatch, request):
    """The backends available, each with a function giving the summary of
    a figure (None for the null backend)."""
    found = {"null": lambda fig: None}
    if HAVE["pyqtgraph"]:
        request.getfixturevalue("inprocess")
        found["pyqtgraph"] = probes.qt_summary
    found["matplotlib"] = probes.mpl_summary
    if HAVE["pgplot"]:
        probes.install_fake_pgplot(monkeypatch)
        found["pgplot"] = probes.pgplot_summary
    return found


def draw(name, backends):
    """Draws scenario 'name' with each backend; returns the summaries of its
    figures by backend (the null backend's left out)."""
    summaries = {}
    for backend, summary in backends.items():
        figs = SCENARIOS[name](backend)
        try:
            if backend != "null":
                summaries[backend] = [summary(fig) for fig in figs]
        finally:
            for fig in figs:
                fig.close()
    for backend, got in summaries.items():
        probes.assert_same(got, next(iter(summaries.values())), f"{backend}: {name}")
    return next(iter(summaries.values()), None)


def test_images(backends):
    summary = draw("images", backends)
    if summary is None:
        return
    ((fig,),) = [summary]
    p1, p2 = fig["image"]
    assert (p1["title"], p2["title"]) == ("CCD 1", "CCD 2")
    assert p1["limits"] == (0.5, 512.5, 0.5, 384.5)
    assert p1["windows"] == [(20.5, 220.5, 10.5, 160.5), (280.5, 480.5, 200.5, 360.5)]
    # window labels and aperture labels; defect labels and markers
    assert p1["texts"] == ["1", "2", "3", "4", "E1", "F1"]
    assert p2["texts"] == ["12", "46", "E1", "F1"]
    assert (p1["points"], p2["points"]) == (0, 2)
    assert p1["outline"] == (0.5, 512.5, 0.5, 384.5)


def test_fit(backends):
    summary = draw("fit", backends)
    if summary is None:
        return
    ((fig,),) = [summary]
    (panel,) = fig["xy"]
    assert (panel["xlabel"], panel["ylabel"]) == ("Radial distance [unbinned pixels]", "Counts")
    assert panel["points"] == 600
    assert panel["outline"] is not None


def test_lightcurves(backends):
    summary = draw("lightcurves", backends)
    if summary is None:
        return
    ((fig,),) = [summary]
    top, bottom = fig["xy"]
    assert (top["xlabel"], bottom["xlabel"]) == ("", "Time [mins]")
    # panned on by 5, Y limits as set (reversed in the bottom panel)
    assert top["limits"] == (5.0, 15.0, 0.3, 1.5)
    assert bottom["limits"] == (5.0, 15.0, 5.0, 0.0)
    # points from 5 to 12 minutes
    assert top["series"] == [70, 70]
    assert bottom["series"] == [70]
    assert (top["points"], bottom["points"]) == (140, 70)


@pytest.mark.parametrize("name", ["reduce_mag", "reduce_flux", "reduce_tkeep"])
def test_reduce(backends, name):
    summary = draw(name, backends)
    if summary is None:
        return
    lc = summary[0]
    ylabels = [panel["ylabel"] for panel in lc["xy"]]
    if name == "reduce_flux":
        assert ylabels == ["Flux"]
    else:
        assert ylabels == ["Magnitudes", "X", "Y", "% trans", 'FWHM (")']
    assert all(sum(panel["series"]) > 0 for panel in lc["xy"])
    if name == "reduce_mag":
        images = summary[1]["image"]
        assert [panel["title"] for panel in images] == ["CCD 1", "CCD 2"]
        assert all(panel["windows"] for panel in images)


@pytest.mark.parametrize("name", ["reduce_flux", "reduce_tkeep"])
def test_reduce_lcplotfile(backends, monkeypatch, name):
    """reduce's light curve file (lcplotfile) is drawn with matplotlib from
    its buffers of points when the plots close, and shows what the window
    shows at the end: whichever backend draws the window, with no window,
    and with the window closed halfway through."""
    import os

    saved = []
    real = plotting.open_figure

    def record(title, geometry=None, plotfile=None, backend=None, **kwargs):
        fig = real(title, geometry, plotfile, backend, **kwargs)
        if plotfile is not None:
            saved.append(fig)
        return fig

    monkeypatch.setattr(plotting, "open_figure", record)

    def run(backend, **kwargs):
        """The summaries of the window (None if none) and of the file."""
        plotter = reduce_plotter(name, backend, lcplotfile="lc.pdf", **kwargs)
        window = None
        if plotter.lcfig is not None:
            window = backends[backend](plotter.lcfig)
        assert not os.path.exists("lc.pdf")
        plotter.close()
        assert os.path.getsize("lc.pdf") > 1000
        os.remove("lc.pdf")
        if backend == "matplotlib" and plotter.lcfig is not None and "stop" not in kwargs:
            # the points themselves (the summaries count those within the
            # limits)
            for wpanel, fpanel in zip(plotter.lcfig._xy_panels, saved[-1]._xy_panels):
                for wseries, fseries in zip(wpanel._series, fpanel._series):
                    for attr in ("t", "f", "fe", "symb"):
                        np.testing.assert_allclose(
                            getattr(fseries.data, attr), getattr(wseries.data, attr)
                        )
        return window, probes.mpl_summary(saved[-1])

    expected, file = run("matplotlib")
    probes.assert_same(file, expected, "file")
    for backend in backends:
        window, file = run(backend)
        probes.assert_same(file, expected, f"{backend}: file")
        if window is not None:
            probes.assert_same(window, expected, f"{backend}: window")

    # no window
    window, file = run("matplotlib", lcplot=False)
    assert window is None
    probes.assert_same(file, expected, "file without a window")

    # the window closed by the user halfway through: the file still has
    # every point
    window, file = run("matplotlib", stop=lambda plotter: plotter.lcfig._on_close(None))
    assert window["xy"][0]["limits"][1] < expected["xy"][0]["limits"][1]
    probes.assert_same(file, expected, "file after the window closed")


@pytest.mark.parametrize("backend", ["pyqtgraph", "matplotlib", "pgplot"])
def test_cursor(backends, backend):
    # the figure's cursor reports the panel the mouse is over, and the
    # position in it
    if backend not in backends:
        pytest.skip(f"needs {backend}")
    fig = plotting.open_figure("cursor", (8, 4), backend=backend)
    try:
        fig.image_panels(["1", "2", "3"], 2, (0.5, 100.5, 0.5, 50.5))
        for start, panel in ((0, 0), (0, 1), (1, 2), (2, 1)):
            if backend == "pyqtgraph":
                probes.qt_click(fig, panel, 20.0, 30.0, "x")
            elif backend == "matplotlib":
                probes.mpl_click(fig, panel, 20.0, 30.0, "x")
            else:
                import hipercam.plotting.backends.pgplot_ as pgb

                probes.pgplot_click(pgb.pg, fig, start, panel, 20.0, 30.0, "x")
            pid, x, y, key = fig.cursor(1.0, 1.0, start)
            assert (pid, key) == (panel, "x")
            assert (x, y) == pytest.approx((20.0, 30.0), abs=1e-3)
    finally:
        fig.close()
