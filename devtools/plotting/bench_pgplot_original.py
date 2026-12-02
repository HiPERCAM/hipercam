"""
Benchmarks of the ORIGINAL PGPLOT plotting code (pre-refactor; it uses
hipercam.pgp, since removed). Run from the phase-0 commit (git checkout
f31ee1b):

    PYTHONPATH=. python devtools/plotting/bench_pgplot_original.py [device]

The default device is an in-memory PNG raster ('/png'), which measures the
PGPLOT drawing cost without an X server. Pass e.g. '1/xs' to measure a real
window. Results are printed as JSON lines.
"""

import json
import os
import sys
import tempfile
import time

import numpy as np

import hipercam as hcam
from hipercam import reduction
from hipercam.tests import plotting_data as pdat
from trm.pgplot import pgbbuf, pgebuf, pgenv, pgpanl, pgpap, pgsubp


def bench_images(device, nccd, nframes=10):
    ccds = [pdat.make_fullframe_ccd(seed=n + 1) for n in range(nccd)]
    dev = hcam.pgp.Device(device)
    pgpap(12, 0.6)
    nx = min(nccd, 3)
    ny = (nccd + nx - 1) // nx
    pgsubp(nx, ny)
    for _ in ccds:
        pgenv(0.5, 2048.5, 0.5, 1024.5, 1, 0)
    tperc = tdraw = 0.0
    for n in range(nframes):
        for nc, ccd in enumerate(ccds):
            t0 = time.perf_counter()
            vmin, vmax = ccd.percentile((5.0, 99.5))
            t1 = time.perf_counter()
            pgbbuf()
            pgpanl(nc % nx + 1, nc // nx + 1)
            hcam.pgp.pCcd(ccd, "d", dlo=vmin, dhi=vmax)
            pgebuf()
            t2 = time.perf_counter()
            tperc += t1 - t0
            tdraw += t2 - t1
    dev.close()
    return dict(test="images", nccd=nccd, device=device,
                percentile_ms_per_frame=1000 * tperc / nframes,
                draw_ms_per_frame=1000 * tdraw / nframes,
                fps_draw_only=nframes / tdraw)


def bench_lightcurve(device, nframes, checkpoints):
    reduction.update_plots.tzero = None
    rfile = pdat.make_rfile(linear=False, ldevice=device, lwidth=10.0, lheight=7.5)
    rfile["lcplot"]["extend_x"] = 1000.0
    ccds = ["1", "2"]
    out = reduction.setup_plots(rfile, ccds, 2, None, implot=False, lplot=True,
                                psfplot=False)
    imdev, lcdev, psfdev, spanel, tpanel, xpanel, ypanel, lpanel = out
    buffers = reduction.setup_plot_buffers(rfile)
    allres = pdat.make_results(nframes, 1)
    times = []
    for results in allres:
        t0 = time.perf_counter()
        reduction.update_plots(
            results, rfile, False, True, False, None, lcdev, None, None, ccds,
            False, 2, "p", 5, 95, 0, 1000, 0, 0, 0, 0,
            lpanel, xpanel, ypanel, tpanel, spanel, 0.0, *buffers,
        )
        times.append(time.perf_counter() - t0)
    lcdev.close()
    times = np.array(times)
    res = []
    for c in checkpoints:
        seg = times[max(0, c - 500):c]
        res.append(dict(test="lightcurve", device=device, points_per_series=c,
                        mean_update_ms=1000 * seg.mean(),
                        max_update_ms=1000 * seg.max()))
    # a forced full re-plot at the end (what happens whenever limits change)
    return res


if __name__ == "__main__":
    tmp = tempfile.mkdtemp()
    device = sys.argv[1] if len(sys.argv) > 1 else os.path.join(tmp, "bench.png/png")
    for nccd in (1, 5):
        print(json.dumps(bench_images(device, nccd)))
    for r in bench_lightcurve(device, 10000, (1000, 5000, 10000)):
        print(json.dumps(r))
