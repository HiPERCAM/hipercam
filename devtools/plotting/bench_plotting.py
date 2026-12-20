"""
Benchmarks of hipercam.plotting backends (comparable with the timings of
the original PGPLOT code in RESULTS.md).

    PYTHONPATH=. python devtools/plotting/bench_plotting.py MODE [PLOTFILE]

MODE is one of
  pgplot      the PGPLOT backend
  server      the pyqtgraph backend via the plot server (the default use)
  inprocess   the pyqtgraph backend drawing in this process

PLOTFILE, e.g. 'bench.png', draws to a file instead of a window. Results
are printed as JSON lines:

  client_ms_per_frame   time the calling program spends per frame (what a
                        reduction pays)
  frames_drawn_of_sent  frames drawn out of those sent as fast as possible
                        (the server skips frames it cannot keep up with)
  display_ms_per_frame  full time to get a frame on screen (waiting for it
                        to be drawn before sending the next)

Environment variables HIPERCAM_PLOT_OPENGL etc. (see
hipercam/plotting/qt/app.py) apply.
"""

import json
import os
import sys
import time

import numpy as np

from hipercam import plotting
from hipercam.scripts.reduce import ReductionPlotter
from hipercam.tests import plotting_data as pdat


def server_stats(fig):
    t = getattr(fig, "transport", None)
    if t is not None and hasattr(t, "conn"):
        return t.call(("stats",))[1]
    if t is not None and hasattr(t, "dispatcher"):
        return dict(t.dispatcher.stats)
    return None


def finish(fig):
    """Waits until everything has been drawn."""
    t = getattr(fig, "transport", None)
    if t is not None and hasattr(t, "sync"):
        t.sync()
    else:
        fig.refresh()


def bench_images(mode, plotfile, nccd, nframes=40):
    ccds = [pdat.make_fullframe_ccd(seed=n + 1) for n in range(nccd)]
    lims = [ccd.percentile((5.0, 99.5)) for ccd in ccds]
    backend = "pgplot" if mode == "pgplot" else "pyqtgraph"
    fig = plotting.open_figure("bench: images", (12, 7.2), plotfile, backend=backend)
    nx = min(nccd, 3)
    panels = fig.image_panels([f"CCD {n + 1}" for n in range(nccd)], nx,
                              (0.5, 2048.5, 0.5, 1024.5))
    # one frame to set things up
    for panel, ccd, (vmin, vmax) in zip(panels, ccds, lims):
        panel.show_ccd(ccd, vmin, vmax)
    finish(fig)
    before = server_stats(fig)

    t0 = time.perf_counter()
    for n in range(nframes):
        for panel, ccd, (vmin, vmax) in zip(panels, ccds, lims):
            # vary the scaling so that each frame differs
            panel.show_ccd(ccd, vmin, vmax * (1 + 0.01 * (n % 5)))
        fig.refresh()
    t1 = time.perf_counter()
    finish(fig)
    after = server_stats(fig)
    drawn = nframes if after is None else (after["images"] - before["images"]) / nccd

    # now wait for each frame to be drawn before sending the next: the time
    # per frame is then the full cost of display (transfer + drawing)
    nsync = 15
    t3 = time.perf_counter()
    for n in range(nsync):
        for panel, ccd, (vmin, vmax) in zip(panels, ccds, lims):
            panel.show_ccd(ccd, vmin, vmax * (1 + 0.01 * (n % 5)))
        fig.refresh()
        finish(fig)
    t4 = time.perf_counter()
    fig.close()
    return dict(
        test="images", mode=mode, plotfile=plotfile, nccd=nccd,
        client_ms_per_frame=1000 * (t1 - t0) / nframes,
        frames_drawn_of_sent=f"{drawn:.0f}/{nframes}",
        display_ms_per_frame=1000 * (t4 - t3) / nsync,
        display_fps=nsync / (t4 - t3),
        opengl=os.environ.get("HIPERCAM_PLOT_OPENGL", "default"),
    )


def bench_lightcurve(mode, plotfile, nframes=10000, checkpoints=(1000, 5000, 10000)):
    backend = "pgplot" if mode == "pgplot" else "pyqtgraph"
    rfile = pdat.make_rfile(linear=False)
    rfile["lcplot"]["extend_x"] = 1000.0
    plotter = ReductionPlotter(rfile, ["1", "2"], 2, None, implot=False, lcplot=True,
                               psfplot=False, backend=backend,
                               plotfiles={"lc": plotfile} if plotfile else None)
    allres = pdat.make_results(nframes, 1)
    times = []
    t0 = time.perf_counter()
    for results in allres:
        t = time.perf_counter()
        plotter.update(results)
        times.append(time.perf_counter() - t)
    t1 = time.perf_counter()
    finish(plotter.lcfig)
    t2 = time.perf_counter()
    plotter.close()
    times = np.array(times)
    out = []
    for c in checkpoints:
        seg = times[max(0, c - 500):c]
        out.append(dict(test="lightcurve", mode=mode, plotfile=plotfile,
                        points_per_series=c, mean_update_ms=1000 * seg.mean(),
                        max_update_ms=1000 * seg.max()))
    out.append(dict(test="lightcurve_total", mode=mode, plotfile=plotfile, updates=nframes,
                    client_s=t1 - t0, until_drawn_s=t2 - t0))
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    plotfile = sys.argv[2] if len(sys.argv) > 2 else None
    if mode == "inprocess":
        from hipercam.plotting.qt import client

        client.INPROCESS = True
    for nccd in (1, 5):
        print(json.dumps(bench_images(mode, plotfile, nccd)), flush=True)
    for r in bench_lightcurve(mode, plotfile):
        print(json.dumps(r), flush=True)
    if mode == "server":
        from hipercam.plotting.qt.client import stop_server

        stop_server()
