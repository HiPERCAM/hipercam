"""
Timings of the plotting backends, run only when asked for::

    pytest -m perf hipercam/tests/plotting

They print their numbers in the terminal summary rather than checking them,
for comparing backends and changes, and catching slowdowns. Each backend
draws full-frame images (1 and 5 CCDs) and reduce's light curves from the
synthetic data of data.py:

    null        the program's own cost, with nothing drawn (for images,
                just the calls, as the intensity limits are worked out
                beforehand)
    pgplot      PGPLOT on its null device, which does all the work but
                shows nothing
    qt          Qt drawing in the test's process
    qt-server   Qt through a plot server of the test's own
    matplotlib  matplotlib with its Agg backend, drawing but showing nothing

The tests run on Qt's offscreen platform and matplotlib's Agg, as all the
tests do, so the times for drawing on screen will differ. To draw on the
real display instead, with your usual matplotlib backend (windows flash up
on the screen while they run):

    HIPERCAM_TEST_DISPLAY=1 pytest -m perf hipercam/tests/plotting

For images:

    program     the program's time per frame, sending frames as fast as it
                can (what a reduction pays)
    drawn       frames drawn of those sent (the plot server skips frames it
                cannot keep up with)
    display     time per frame, waiting for each to be drawn before sending
                the next

For light curves, the program's mean and longest time per update over the
500 updates before 1000, 5000 and 10000 points per series, and its total
time for all the updates and until they are drawn.

Each time is also given as a rate (frames or updates per second), which is
what matters for keeping up with the data.
"""

import time

import numpy as np
import pytest

from hipercam import plotting
from hipercam.tests.plotting import data as pdat

pytestmark = pytest.mark.perf


@pytest.fixture(params=["null", "pgplot", "qt", "qt-server", "matplotlib"])
def backend(request, monkeypatch, workdir):
    """The name of each backend measured, as passed to open_figure, set up
    to draw as described above. Returns (label, name)."""
    label = request.param
    if label in ("null", "matplotlib"):
        return label, label

    if label == "pgplot":
        pytest.importorskip("trm.pgplot")
        import hipercam.plotting.backends.pgplot_ as pgb

        def open_null(title, geometry, plotfile=None, default_size=None):
            return pgb.PgplotFigure("/null", False, *geometry[:2], default_size)

        monkeypatch.setattr(pgb, "open_pgplot_figure", open_null)
        return label, "pgplot"

    pytest.importorskip("pyqtgraph")
    if label == "qt":
        request.getfixturevalue("inprocess")
        return label, "pyqtgraph"

    from hipercam.plotting.qt import client

    request.getfixturevalue("server_dir")
    monkeypatch.setattr(client, "_socket", None)
    request.addfinalizer(stop_server)
    return label, "pyqtgraph"


def stop_server():
    from hipercam.plotting.qt import client

    # give up the transport first, so that it does not report the server lost
    if client._socket is not None:
        client._socket.alive = False
    client.stop_server()


def row(what, label, measures):
    """A line of the report, its measures starting in the same column on
    every line."""
    return f"{what:36s} {label:10s}  {measures}"


def server_stats(fig):
    """The plot server's counts of what it has drawn (None for backends
    without one)."""
    transport = getattr(fig, "transport", None)
    if transport is None:
        return None
    if hasattr(transport, "dispatcher"):
        return dict(transport.dispatcher.stats)
    return transport.call(("stats",))[1]


def finish(fig):
    """Waits until everything sent has been drawn."""
    transport = getattr(fig, "transport", None)
    if transport is not None:
        transport.sync()
    else:
        fig.refresh()


@pytest.mark.parametrize("nccd", [1, 5])
def test_images(backend, nccd, perf_report):
    label, name = backend
    nframes, nsync = 40, 15
    ccds = [pdat.make_fullframe_ccd(seed=n + 1) for n in range(nccd)]
    limits = [ccd.percentile((5.0, 99.5)) for ccd in ccds]
    fig = plotting.open_figure("perf: images", (12, 7.2), backend=name)
    panels = fig.image_panels([f"CCD {n + 1}" for n in range(nccd)], min(nccd, 3),
                              (0.5, 2048.5, 0.5, 1024.5))

    def send(n):
        for panel, ccd, (vmin, vmax) in zip(panels, ccds, limits):
            # vary the scaling so that each frame differs
            panel.show_ccd(ccd, vmin, vmax * (1 + 0.01 * (n % 5)))
        fig.refresh()

    try:
        # one frame to set things up
        send(0)
        finish(fig)
        before = server_stats(fig)

        t0 = time.perf_counter()
        for n in range(nframes):
            send(n)
        program = (time.perf_counter() - t0) / nframes
        finish(fig)
        after = server_stats(fig)
        drawn = nframes if after is None else (after["images"] - before["images"]) / nccd

        # each frame drawn before the next is sent: the full cost of display
        t0 = time.perf_counter()
        for n in range(nsync):
            send(n)
            finish(fig)
        display = (time.perf_counter() - t0) / nsync
    finally:
        fig.close()

    perf_report(row(
        f"images, {nccd} CCD{'s' if nccd > 1 else ''}", label,
        f"program {1000 * program:8.3f} ms/frame {1 / program:8.0f}/s, "
        f"drawn {drawn:2.0f}/{nframes}, "
        f"display {1000 * display:8.3f} ms/frame {1 / display:8.0f}/s",
    ))


@pytest.mark.parametrize("tkeep", [0.0, 5.0], ids=["all", "tkeep"])
def test_lightcurves(backend, perf_report, tkeep):
    from hipercam.scripts.reduce import ReductionPlotter

    label, name = backend
    rfile = pdat.make_rfile(linear=False)
    if tkeep:
        # the last 5 minutes (150 points) in view, sliding on every update
        nframes, checkpoints = 2000, (1000, 2000)
        title = "light curves, tkeep 5,"
    else:
        # all the points in view, so that none are trimmed
        nframes, checkpoints = 10000, (1000, 5000, 10000)
        rfile["lcplot"]["extend_x"] = 1000.0
        title = "light curves,"
    plotter = ReductionPlotter(rfile, ["1", "2"], 2, None, implot=False, lcplot=True,
                               psfplot=False, tkeep=tkeep, backend=name)
    times = []
    try:
        t0 = time.perf_counter()
        for results in pdat.make_results(nframes, 1):
            t = time.perf_counter()
            plotter.update(results)
            times.append(time.perf_counter() - t)
        total = time.perf_counter() - t0
        finish(plotter.lcfig)
        drawn = time.perf_counter() - t0
    finally:
        plotter.close()

    times = 1000 * np.array(times)
    for n in checkpoints:
        segment = times[max(0, n - 500):n]
        perf_report(row(
            f"{title} {n} {'updates' if tkeep else 'points'}", label,
            f"update  {segment.mean():8.3f} ms mean {1000 / segment.mean():8.0f}/s, "
            f"{segment.max():8.3f} ms longest",
        ))
    perf_report(row(
        f"{title} {nframes} updates", label,
        f"program {total:8.3f}  s total {nframes / total:9.0f}/s, "
        f"{drawn:8.3f}  s until drawn {nframes / drawn:8.0f}/s",
    ))
