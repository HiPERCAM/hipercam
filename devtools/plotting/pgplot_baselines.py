"""
Generates reference PNG images from the ORIGINAL PGPLOT plotting code
(hipercam.pgp + reduction.setup_plots/update_plots as they were before the
plotting backend refactor). These act as the visual reference that later
backends are compared against.

This script only works against the pre-refactor code (hipercam.pgp has
since been removed). It is kept for the record and so the baselines can be
regenerated from the phase-0 commit:

    git checkout f31ee1b
    PYTHONPATH=. python devtools/plotting/pgplot_baselines.py devtools/plotting/baselines

"""

import os
import sys

import numpy as np

import hipercam as hcam
from hipercam import reduction
from hipercam.tests import plotting_data as pdat
from trm.pgplot import (
    pgbox, pgenv, pgeras, pglab, pgline, pgpanl, pgpap, pgpt, pgsch, pgsci,
    pgsubp, pgswin, pgvstd, pgcirc, pgpt1,
)

P = hcam.pgp.Params


def scenario_images(outdir):
    """Image panels: two CCDs, apertures on one, defects on the other, as
    rtplot / reduce plot them."""
    mccd = pdat.make_mccd()
    dev = hcam.pgp.Device(os.path.join(outdir, "images.png/png"))
    pgpap(10, 0.5)
    pgsubp(2, 1)
    xlo, xhi, ylo, yhi = 0.5, 512.5, 0.5, 384.5
    for cnam in mccd:
        pgsci(P["axis.ci"])
        pgsch(P["axis.number.ch"])
        pgenv(xlo, xhi, ylo, yhi, 1, 0)
        pgsci(P["axis.label.ci"])
        pgsch(P["axis.label.ch"])
        pglab("X", "Y", "CCD {:s}".format(cnam))

    pgpanl(1, 1)
    vmin, vmax = hcam.pgp.pCcd(mccd["1"], "p", 5.0, 99.5)
    hcam.pgp.pCcdAper(pdat.make_ccdaper())
    pgpanl(2, 1)
    hcam.pgp.pCcd(mccd["2"], "p", 5.0, 99.5)
    hcam.pgp.pCcdDefect(pdat.make_ccddefect())
    dev.close()
    print("images:", vmin, vmax)


def _run_reduction(outdir, name, rfile, nframes, ngroup, tkeep, implot):
    reduction.update_plots.tzero = None
    if implot:
        rfile["general"]["idevice"] = os.path.join(outdir, name + "_image.png/png")
    rfile["general"]["ldevice"] = os.path.join(outdir, name + ".png/png")
    rfile["general"]["lwidth"] = 10.0
    rfile["general"]["lheight"] = 7.5
    ccds = ["1", "2"]
    mccd = pdat.make_mccd()
    plot_lims = (0.5, 512.5, 0.5, 384.5)
    imdev, lcdev, psfdev, spanel, tpanel, xpanel, ypanel, lpanel = reduction.setup_plots(
        rfile, ccds, 2, plot_lims, implot=implot, lplot=True, psfplot=False
    )
    lbuffer, xbuffer, ybuffer, tbuffer, sbuffer = reduction.setup_plot_buffers(rfile)
    for results in pdat.make_results(nframes, ngroup):
        reduction.update_plots(
            results, rfile, implot, True, False, imdev, lcdev, psfdev, mccd.copy(),
            ccds, False, 2, "p", 5.0, 99.5, 0.0, 1000.0, *plot_lims,
            lpanel, xpanel, ypanel, tpanel, spanel, tkeep,
            lbuffer, xbuffer, ybuffer, tbuffer, sbuffer,
        )
    lcdev.close()
    if imdev is not None:
        imdev.close()


def scenario_reduce_mag(outdir):
    _run_reduction(outdir, "reduce_mag", pdat.make_rfile(linear=False), 400, 1, 0.0, True)


def scenario_reduce_flux(outdir):
    rf = pdat.make_rfile(linear=True, position=False, transmission=False, seeing=False)
    _run_reduction(outdir, "reduce_flux", rf, 400, 4, 0.0, False)


def scenario_reduce_tkeep(outdir):
    _run_reduction(outdir, "reduce_tkeep", pdat.make_rfile(linear=False), 400, 1, 5.0, False)


def scenario_fit(outdir):
    """Copy of rtplot's profile-fit plot with synthetic values."""
    rng = np.random.default_rng(5)
    sky, height, fwhm = 100.0, 1000.0, 4.0
    R = rng.uniform(0, 30, 600)
    alpha = 4 * np.log(2.0) / fwhm**2
    data = sky + height * np.exp(-alpha * R**2) + rng.normal(0, 15, R.size)
    ok = np.ones_like(R, dtype=bool)
    ok[::50] = False

    dev = hcam.pgp.Device(os.path.join(outdir, "fit.png/png"))
    pgpap(8, 0.75)
    vmin = min(sky, sky + height, data.min())
    vmax = max(sky, sky + height, data.max())
    extent = vmax - vmin
    pgeras()
    pgvstd()
    pgswin(0, R.max(), vmin - 0.05 * extent, vmax + 0.05 * extent)
    pgsci(4)
    pgbox("bcnst", 0, 0, "bcnst", 0, 0)
    pgsci(2)
    pglab("Radial distance [unbinned pixels]", "Counts", "")
    pgsci(1)
    pgpt(R[ok], data[ok], 1)
    pgsci(2)
    pgpt(R[~ok], data[~ok], 5)
    pgsci(3)
    r = np.linspace(0, R.max(), 400)
    pgline(r, sky + height * np.exp(-alpha * r**2))
    dev.close()


SCENARIOS = {
    "images": scenario_images,
    "reduce_mag": scenario_reduce_mag,
    "reduce_flux": scenario_reduce_flux,
    "reduce_tkeep": scenario_reduce_tkeep,
    "fit": scenario_fit,
}

if __name__ == "__main__":
    outdir = sys.argv[1] if len(sys.argv) > 1 else "devtools/plotting/baselines"
    os.makedirs(outdir, exist_ok=True)
    names = sys.argv[2:] or list(SCENARIOS)
    for name in names:
        SCENARIOS[name](outdir)
        print("done", name)
