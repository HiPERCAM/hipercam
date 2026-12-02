"""
Times drawing in a plot window, in-process: the cost of updating the
images and painting them, isolated from the plot server and data transfer.

    PYTHONPATH=. python devtools/plotting/bench_draw.py            # all variants
    PYTHONPATH=. python devtools/plotting/bench_draw.py one IMAGE GL NCCD

IMAGE is the image item (HIPERCAM_PLOT_IMAGE: fast, fast-full, pyqtgraph),
GL 0/1 (HIPERCAM_PLOT_OPENGL). Each variant runs in its own process since
both must be chosen before Qt starts. Prints JSON lines with medians of

  update_ms   handling the frame message (data -> items)
  paint_ms    app.processEvents(), which performs the paint
  frame_ms    the two together
"""

import json
import os
import subprocess
import sys
import time

import numpy as np


def one(image, gl, nccd, frames=60, warmup=10):
    os.environ["HIPERCAM_PLOT_IMAGE"] = image
    os.environ["HIPERCAM_PLOT_OPENGL"] = gl
    from hipercam.plotting.qt.app import get_app
    from hipercam.plotting.qt.dispatch import Dispatcher
    from hipercam.plotting.scaling import ccd_image
    from hipercam.tests import plotting_data as pdat

    app = get_app()
    d = Dispatcher()
    noreply = lambda r: None
    d.handle(("open", "tok", "bench", "bench", 0, 0, False, None), noreply)
    win = d.windows["bench"]
    win.resize(1200, 800)
    nx = min(nccd, 3)
    ny = (nccd + nx - 1) // nx
    d.handle(("image_panels", "tok", [f"CCD {n+1}" for n in range(nccd)], nx, ny,
              (0.5, 2048.5, 0.5, 1024.5), None), noreply)
    ccds = [pdat.make_fullframe_ccd(seed=n + 1) for n in range(nccd)]
    imgs = [ccd_image(c) for c in ccds]
    lims = [c.percentile((5.0, 99.5)) for c in ccds]
    for _ in range(5):
        app.processEvents()
        time.sleep(0.05)

    upd, pnt = [], []
    for n in range(warmup + frames):
        t0 = time.perf_counter()
        for pid, (img, (lo, hi)) in enumerate(zip(imgs, lims)):
            d.handle(("frame", "tok", pid, img, lo, hi * (1 + 0.01 * (n % 5)), True, []),
                     noreply)
        d.flush()
        t1 = time.perf_counter()
        app.processEvents()
        t2 = time.perf_counter()
        if n >= warmup:
            upd.append(t1 - t0)
            pnt.append(t2 - t1)
    upd, pnt = 1e3 * np.array(upd), 1e3 * np.array(pnt)
    print(json.dumps(dict(
        image=image, opengl=gl, nccd=nccd, update_ms=float(np.median(upd)),
        paint_ms=float(np.median(pnt)), frame_ms=float(np.median(upd + pnt)),
        frame_ms_p95=float(np.percentile(upd + pnt, 95)),
        dpr=win.devicePixelRatioF(), platform=app.platformName(),
    )), flush=True)
    win.close()


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "one":
        one(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        for nccd in (1, 5):
            for image in ("pyqtgraph", "fast", "fast-full"):
                for gl in ("0", "1"):
                    subprocess.run([sys.executable, __file__, "one", image, gl, str(nccd)])
