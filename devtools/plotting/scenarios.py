"""
Plotting scenarios (first written to compare with renders by the original
PGPLOT code), expressed with the hipercam.plotting API so that they can be
rendered by any backend:

    PYTHONPATH=. python devtools/plotting/scenarios.py BACKEND OUTDIR [EXT] [names...]

e.g. 'pgplot /tmp/out png' or 'pyqtgraph /tmp/out png'.
"""

import os
import sys

import numpy as np

from hipercam import plotting
from hipercam.plotting import PanelSpec
from hipercam.plotting.primitives import Markers, Polyline
from hipercam.plotting.style import Symbol
from hipercam.tests.plotting import data as pdat


def _fig(backend, outdir, name, ext, width, height):
    path = os.path.join(outdir, f"{name}.{ext}")
    return plotting.open_figure(name, (width, height), path, backend=backend)


def scenario_images(backend, outdir, ext="png"):
    mccd = pdat.make_mccd()
    fig = _fig(backend, outdir, "images", ext, 10, 5)
    p1, p2 = fig.image_panels(["CCD 1", "CCD 2"], 2, (0.5, 512.5, 0.5, 384.5))
    vmin, vmax = plotting.intensity_limits(mccd["1"], "p", (5.0, 99.5))
    p1.show_ccd(mccd["1"], vmin, vmax)
    p1.apertures(pdat.make_ccdaper())
    vmin, vmax = plotting.intensity_limits(mccd["2"], "p", (5.0, 99.5))
    p2.show_ccd(mccd["2"], vmin, vmax)
    p2.defects(pdat.make_ccddefect())
    fig.close()


def scenario_fit(backend, outdir, ext="png"):
    rng = np.random.default_rng(5)
    sky, height, fwhm = 100.0, 1000.0, 4.0
    R = rng.uniform(0, 30, 600)
    alpha = 4 * np.log(2.0) / fwhm**2
    data = sky + height * np.exp(-alpha * R**2) + rng.normal(0, 15, R.size)
    ok = np.ones_like(R, dtype=bool)
    ok[::50] = False
    vmin = min(sky, sky + height, data.min())
    vmax = max(sky, sky + height, data.max())
    extent = vmax - vmin

    fig = _fig(backend, outdir, "fit", ext, 8, 6)
    (panel,) = fig.xy_panels(
        [PanelSpec("Counts", 0, R.max(), vmin - 0.05 * extent, vmax + 0.05 * extent)],
        "Radial distance [unbinned pixels]",
    )
    r = np.linspace(0, R.max(), 400)
    panel.draw([
        Markers(R[ok], data[ok], Symbol.DOT, col="black"),
        Markers(R[~ok], data[~ok], Symbol.CROSS, col="red"),
        Polyline(r, sky + height * np.exp(-alpha * r**2), "green"),
    ])
    fig.close()


def _reduce(backend, outdir, ext, name, rfile, nframes, ngroup, tkeep, implot):
    from hipercam.scripts.reduce import ReductionPlotter

    plotfiles = dict(lc=os.path.join(outdir, f"{name}.{ext}"))
    if implot:
        plotfiles["im"] = os.path.join(outdir, f"{name}_image.{ext}")
    ccds = ["1", "2"]
    mccd = pdat.make_mccd()
    plotter = ReductionPlotter(
        rfile, ccds, 2, (0.5, 512.5, 0.5, 384.5), implot=implot, lcplot=True,
        psfplot=False, msub=False, iset="p", ilim=(5.0, 99.5),
        tkeep=tkeep, backend=backend, plotfiles=plotfiles,
    )
    for results in pdat.make_results(nframes, ngroup):
        plotter.update(results, mccd.copy())
    plotter.close()


def scenario_reduce_mag(backend, outdir, ext="png"):
    _reduce(backend, outdir, ext, "reduce_mag", pdat.make_rfile(linear=False), 400, 1,
            0.0, True)


def scenario_reduce_flux(backend, outdir, ext="png"):
    rf = pdat.make_rfile(linear=True, position=False, transmission=False, seeing=False)
    _reduce(backend, outdir, ext, "reduce_flux", rf, 400, 4, 0.0, False)


def scenario_reduce_tkeep(backend, outdir, ext="png"):
    _reduce(backend, outdir, ext, "reduce_tkeep", pdat.make_rfile(linear=False), 400, 1,
            5.0, False)


SCENARIOS = {
    "images": scenario_images,
    "fit": scenario_fit,
    "reduce_mag": scenario_reduce_mag,
    "reduce_flux": scenario_reduce_flux,
    "reduce_tkeep": scenario_reduce_tkeep,
}

if __name__ == "__main__":
    backend, outdir = sys.argv[1], sys.argv[2]
    ext = sys.argv[3] if len(sys.argv) > 3 else "png"
    names = sys.argv[4:] or list(SCENARIOS)
    os.makedirs(outdir, exist_ok=True)
    for name in names:
        SCENARIOS[name](backend, outdir, ext)
        print("done", name)
