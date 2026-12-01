"""
Exercises the plot server: opens windows through it, plots images and
light curves, then has the server export the windows as PNGs.

    QT_QPA_PLATFORM=offscreen HIPERCAM_PLOT_DIR=/tmp/x PYTHONPATH=. \
        python devtools/plotting/server_check.py OUTDIR
"""

import os
import sys
import time

from hipercam import plotting
from hipercam.reduction import ReductionPlotter
from hipercam.tests import plotting_data as pdat


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    t0 = time.perf_counter()

    # image window
    dev = plotting.open_device("5/xs", 10, 5, "server check", backend="pyqtgraph")
    t1 = time.perf_counter()
    print(f"connect + open: {t1 - t0:.2f} s")
    mccd = pdat.make_mccd()
    p1, p2 = dev.image_panels(["CCD 1", "CCD 2"], 2, 0.5, 512.5, 0.5, 384.5)
    for n in range(20):
        p1.plot_ccd(mccd["1"], "p", 5.0, 99.5)
        p1.apertures(pdat.make_ccdaper())
        p2.plot_ccd(mccd["2"], "p", 5.0, 99.5)
        p2.defects(pdat.make_ccddefect())
        dev.refresh()

    # light curves through the reduction plotter
    rfile = pdat.make_rfile(linear=False, ldevice="6/xs", lwidth=10.0, lheight=7.5)
    plotter = ReductionPlotter(rfile, ["1", "2"], 2, None, implot=False, lplot=True,
                               psfplot=False, backend="pyqtgraph")
    for results in pdat.make_results(400, 1):
        plotter.update(results)

    transport = dev.transport
    print("sync:", transport.sync())
    for d, name in ((dev, "server_images.png"), (plotter.lcdev, "server_lc.png")):
        reply = transport.call(("save", d.token, os.path.abspath(os.path.join(outdir, name))))
        print(reply)
    dev.close()
    plotter.close()
    print(f"total: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main(sys.argv[1])
