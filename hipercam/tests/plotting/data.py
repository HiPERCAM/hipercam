"""
Deterministic synthetic data for exercising the plotting code, and plotting
scenarios that draw it with any backend.

Used by the plotting tests. Only the scenarios touch a plot window. Each
scenario takes a backend and an optional plot file, so they can be drawn to
look at: for each figure of SCENARIOS["images"]("matplotlib", "images.png"),
fig.close() writes images.png.
"""

from collections import OrderedDict

import numpy as np

import hipercam as hcam
from hipercam import defect
from hipercam.group import Group
from hipercam.window import Window, Winhead
from hipercam.ccd import CCD, MCCD
from hipercam.aperture import Aperture, CcdAper

# (label, llx, lly, nx, ny, xbin, ybin)
SMALL_WINDOWS = (
    ("E1", 21, 11, 200, 150, 1, 1),
    ("F1", 281, 201, 100, 80, 2, 2),
)

# stars: (x, y, amplitude, fwhm) in unbinned pixel coordinates
STARS = (
    (80.0, 60.0, 2000.0, 4.0),
    (150.0, 110.0, 800.0, 4.0),
    (340.0, 260.0, 1500.0, 5.0),
    (420.0, 300.0, 600.0, 5.0),
)


def make_window(llx, lly, nx, ny, xbin, ybin, stars, sky=100.0, noise=10.0, rng=None):
    """Window with Gaussian stars on a noisy sky."""
    rng = np.random.default_rng(1) if rng is None else rng
    x = llx + (xbin - 1) / 2 + xbin * np.arange(nx)
    y = lly + (ybin - 1) / 2 + ybin * np.arange(ny)
    X, Y = np.meshgrid(x, y)
    data = np.full((ny, nx), sky, dtype=np.float32)
    for xs, ys, amp, fwhm in stars:
        alpha = 4 * np.log(2) / fwhm**2
        data += (xbin * ybin * amp * np.exp(-alpha * ((X - xs) ** 2 + (Y - ys) ** 2))).astype(
            np.float32
        )
    data += rng.normal(0.0, noise, size=data.shape).astype(np.float32)
    return Window(Winhead(llx, lly, nx, ny, xbin, ybin, "LL"), data)


def make_ccd(windows=SMALL_WINDOWS, nxtot=512, nytot=384, stars=STARS, seed=1, scale=1.0):
    rng = np.random.default_rng(seed)
    winds = Group(Window)
    for label, llx, lly, nx, ny, xbin, ybin in windows:
        sstars = [(x, y, scale * a, f) for x, y, a, f in stars]
        winds[label] = make_window(llx, lly, nx, ny, xbin, ybin, sstars, rng=rng)
    return CCD(winds, nxtot, nytot)


def make_mccd(nccd=2, **kwargs):
    ccds = Group(CCD)
    for n in range(nccd):
        ccds[str(n + 1)] = make_ccd(seed=n + 1, scale=1.0 / (n + 1), **kwargs)
    return MCCD(ccds)


def make_fullframe_ccd(seed=1):
    """A HiPERCAM-sized CCD: 2048x1024 split into four 1024x512 quadrants."""
    windows = (
        ("E1", 1, 1, 1024, 512, 1, 1),
        ("F1", 1025, 1, 1024, 512, 1, 1),
        ("G1", 1025, 513, 1024, 512, 1, 1),
        ("H1", 1, 513, 1024, 512, 1, 1),
    )
    stars = [(300.0 + 150 * i, 200.0 + 70 * i, 3000.0 / (i + 1), 5.0) for i in range(10)]
    return make_ccd(windows, 2048, 1024, stars=stars, seed=seed)


def make_ccdaper():
    """Apertures exercising target/reference/link/mask/extra drawing."""
    ca = CcdAper()
    ca["1"] = Aperture(80.0, 60.0, 6.0, 10.0, 15.0, False, mask=[(15.0, 10.0, 4.0)],
                       extra=[(-12.0, 8.0)])
    ca["2"] = Aperture(150.0, 110.0, 6.0, 10.0, 15.0, True)
    ca["3"] = Aperture(340.0, 260.0, 7.0, 12.0, 18.0, False, link="2")
    ca["4"] = Aperture(420.0, 300.0, 7.0, 12.0, 18.0, True)
    return ca


def make_ccddefect():
    cd = defect.CcdDefect()
    M, S = defect.Severity.MODERATE, defect.Severity.SEVERE
    cd["1"] = defect.Point(M, 100.0, 100.0)
    cd["2"] = defect.Point(S, 120.0, 90.0)
    cd["3"] = defect.Line(M, 30.0, 20.0, 30.0, 140.0)
    cd["4"] = defect.Line(S, 300.0, 210.0, 460.0, 210.0)
    cd["5"] = defect.Hot(M, 60.0, 40.0, 12.3)
    cd["6"] = defect.Hot(S, 380.0, 250.0, 45.6)
    return cd


#
# Reduction (light curve) inputs
#

def make_rfile(linear=False, position=True, transmission=True, seeing=True,
               y_fixed=False, tkeep_extend=10.0, xrange=0.0):
    """Minimal Rfile containing what the reduction plotting code reads."""
    from hipercam.reduction import Rfile

    rf = Rfile()
    rf["general"] = OrderedDict(skipbadt=False, scale=0.3)
    rf["lcplot"] = OrderedDict(extend_x=tkeep_extend, xrange=xrange)
    lplot = [
        dict(ccd="1", targ="1", comp="2", off=0.0, fac=1.0, dcol="red",
             ecol="mauve"),
        dict(ccd="2", targ="1", comp="2", off=0.3 if not linear else 0.0, fac=1.0,
             dcol="green", ecol=None),
    ]
    rf["light"] = OrderedDict(plot=lplot, linear=linear, y_fixed=y_fixed,
                              y1=0.0, y2=0.0, extend_y=0.1)
    rf.position = position
    rf.transmission = transmission
    rf.seeing = seeing
    if position:
        rf["position"] = OrderedDict(
            plot=[dict(ccd="1", targ="2", dcol="blue", ecol=None)],
            height=0.5, x_fixed=False, x_min=-5.0, x_max=5.0,
            y_fixed=False, y_min=-5.0, y_max=5.0, extend_y=0.2,
        )
    if transmission:
        rf["transmission"] = OrderedDict(
            plot=[dict(ccd="1", targ="2", dcol="purple", ecol=None)],
            height=0.5, ymax=110.0,
        )
    if seeing:
        rf["seeing"] = OrderedDict(
            plot=[dict(ccd="1", targ="2", dcol="orange",
                       ecol="mud")],
            height=0.5, ymax=2.0, y_fixed=False, extend_y=0.2,
        )
    rf.aper = {"1": make_ccdaper(), "2": make_ccdaper()}
    return rf


def make_results(nframes=300, ngroup=1, cadence=2.0, seed=3, ccds=("1", "2")):
    """Generates lists of 'results' in the format returned by
    reduction.ProcessCCDs, one per group of ngroup frames."""
    rng = np.random.default_rng(seed)
    mjd0 = 60000.1
    allres = []
    aper = make_ccdaper()
    for start in range(0, nframes, ngroup):
        results = []
        for cnam in ccds:
            res = []
            for nf in range(start, min(start + ngroup, nframes)):
                t = mjd0 + nf * cadence / 86400.0
                phase = nf / 120.0
                ftarg = 10000 * (1 + 0.2 * np.sin(2 * np.pi * phase))
                if 0.45 < (phase % 1) < 0.55:
                    ftarg *= 0.4
                fcomp = 20000.0 * (1 - 0.3 * (nf > 0.7 * nframes))
                reses = {}
                for apnam, f in (("1", ftarg), ("2", fcomp)):
                    flag = np.uint32(0)
                    if apnam == "1" and nf % 37 == 5:
                        flag |= hcam.TARGET_SATURATED
                    elif apnam == "1" and nf % 41 == 7:
                        flag |= hcam.TARGET_NONLINEAR
                    fe = np.sqrt(f)
                    reses[apnam] = dict(
                        counts=f + rng.normal(0, fe), countse=fe, flag=flag,
                        x=100.0 + 0.002 * nf + rng.normal(0, 0.05), xe=0.05,
                        y=80.0 - 0.003 * nf + rng.normal(0, 0.05), ye=0.05,
                        fwhm=4.0 + 0.5 * np.sin(nf / 50) + rng.normal(0, 0.1),
                        fwhme=0.1,
                    )
                mjdint = int(t)
                res.append((nf + 1, {}, aper, reses, mjdint, t - mjdint, True, 1.0))
            results.append((cnam, res))
        allres.append(results)
    return allres


def write_frames(n=3):
    """Writes n synthetic frames and a list of them ('frames.lis') in the
    current directory."""
    names = []
    for i in range(n):
        m = make_mccd()
        m.head["TIMSTAMP"] = "2026-12-01T00:00:%02d.000" % i
        m.head["EXPTIME"] = 1.0
        m.write(f"f{i}.hcm")
        names.append(f"f{i}.hcm")
    with open("frames.lis", "w") as fout:
        fout.write("\n".join(names) + "\n")


#: rtplot arguments for the frames that write_frames writes
RTPLOT_ARGS = [
    "source=hf", "imwidth=0", "imheight=0", "flist=frames.lis", "trim=no", "ccd=0",
    "nx=2", "pause=0", "plotall=no", "bias=none", "dark=none", "flat=none",
    "fmap=none", "setup=no", "msub=no", "iset=p", "plo=5", "phi=99.5",
    "xlo=0.5", "xhi=512.5", "ylo=0.5", "yhi=384.5",
]


#
# Plotting scenarios: the same plots drawn by any backend
#
# Each takes the backend's name, and optionally a file to write, and returns
# its figures, drawn but still open, so that tests can look at them before
# closing them. A scenario's figure is titled after it.
#


def scenario_images(backend, plotfile=None):
    """Two CCDs, one with apertures and one with defects."""
    from hipercam import plotting

    mccd = make_mccd()
    fig = plotting.open_figure("images", (10, 5), plotfile, backend)
    p1, p2 = fig.image_panels(["CCD 1", "CCD 2"], 2, (0.5, 512.5, 0.5, 384.5))
    vmin, vmax = plotting.intensity_limits(mccd["1"], "p", (5.0, 99.5))
    p1.show_ccd(mccd["1"], vmin, vmax)
    p1.apertures(make_ccdaper())
    vmin, vmax = plotting.intensity_limits(mccd["2"], "p", (5.0, 99.5))
    p2.show_ccd(mccd["2"], vmin, vmax)
    p2.defects(make_ccddefect())
    return [fig]


def scenario_fit(backend, plotfile=None):
    """A profile fit: the points, the rejected points, and the model."""
    from hipercam import plotting
    from hipercam.plotting import PanelSpec
    from hipercam.plotting.primitives import Markers, Polyline
    from hipercam.plotting.style import Symbol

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

    fig = plotting.open_figure("fit", (8, 6), plotfile, backend)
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
    fig.refresh()
    return [fig]


def scenario_lightcurves(backend, plotfile=None):
    """Stacked light curves, built up as reduce does: points appended in
    batches, Y limits changed, and the X axis panned with the old points
    trimmed."""
    from hipercam import plotting
    from hipercam.plotting import PanelSpec
    from hipercam.plotting.style import Symbol

    fig = plotting.open_figure("light curves", (8, 6), plotfile, backend)
    top, bottom = fig.xy_panels(
        [PanelSpec("Flux", 0, 10, 0, 2, 1.0), PanelSpec("FWHM", 0, 10, 5, 0, 0.5)],
        "Time [mins]",
    )
    target = top.series("red", "green")
    comparison = top.series("blue")
    seeing = bottom.series("black")
    rng = np.random.default_rng(7)

    def add(t):
        f = 1 + 0.2 * np.sin(t) + rng.normal(0, 0.02, len(t))
        symbols = np.where(np.arange(len(t)) % 9 == 4, Symbol.CROSS, Symbol.FILLED_CIRCLE)
        target.append(t, f, 0.02, symbols)
        comparison.append(t, f / 2, 0.01, Symbol.FILLED_CIRCLE)
        seeing.append(t, 3 + 0.1 * np.cos(t), 0.05, Symbol.OPEN_TRIANGLE)
        fig.refresh()

    # (times in exact tenths of a minute)
    add(np.arange(0, 40) / 10)
    add(np.arange(40, 80) / 10)
    top.set_limits(y1=0.3, y2=1.5)
    add(np.arange(80, 95) / 10)
    # pan on by 5 minutes, dropping what is no longer shown
    for panel in (top, bottom):
        panel.pan(5.0)
    for series in (target, comparison, seeing):
        series.trim(5.0)
    add(np.arange(95, 120) / 10)
    return [fig]


#: reduce's plotting scenarios: (nframes, ngroup, tkeep, implot, make_rfile
#: arguments)
REDUCE = {
    "reduce_mag": (400, 1, 0.0, True, dict(linear=False)),
    "reduce_flux": (400, 4, 0.0, False, dict(
        linear=True, position=False, transmission=False, seeing=False
    )),
    "reduce_tkeep": (400, 1, 5.0, False, dict(linear=False)),
}


def reduce_plotter(name, backend, lcplot=True, lcplotfile=None, plotfiles=None,
                   stop=None):
    """Runs reduce's plotting (ReductionPlotter) through the scenario 'name'
    of REDUCE. 'stop' is called with the plotter halfway through. Returns
    the plotter."""
    from hipercam.scripts.reduce import ReductionPlotter

    nframes, ngroup, tkeep, implot, kwargs = REDUCE[name]
    plotter = ReductionPlotter(
        make_rfile(**kwargs), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5), implot=implot,
        lcplot=lcplot, psfplot=False, msub=False, iset="p", ilim=(5.0, 99.5),
        tkeep=tkeep, backend=backend, plotfiles=plotfiles, lcplotfile=lcplotfile,
    )
    mccd = make_mccd()
    groups = make_results(nframes, ngroup)
    for n, results in enumerate(groups):
        if stop is not None and n == len(groups) // 2:
            stop(plotter)
        plotter.update(results, mccd.copy())
    return plotter


def _reduce(name, backend, plotfile):
    import os

    plotfiles = None
    if plotfile is not None:
        stem, ext = os.path.splitext(plotfile)
        plotfiles = dict(lc=plotfile, im=f"{stem}_image{ext}")
    plotter = reduce_plotter(name, backend, plotfiles=plotfiles)
    figs = [plotter.lcfig] + ([plotter.imfig] if plotter.implot else [])
    for fig in figs:
        fig.refresh()
    return figs


def scenario_reduce_mag(backend, plotfile=None):
    """reduce's light curves in magnitudes, and its images."""
    return _reduce("reduce_mag", backend, plotfile)


def scenario_reduce_flux(backend, plotfile=None):
    """reduce's light curves in flux, in groups of 4 frames."""
    return _reduce("reduce_flux", backend, plotfile)


def scenario_reduce_tkeep(backend, plotfile=None):
    """reduce's light curves, keeping the last 5 minutes."""
    return _reduce("reduce_tkeep", backend, plotfile)


SCENARIOS = {
    "images": scenario_images,
    "fit": scenario_fit,
    "lightcurves": scenario_lightcurves,
    "reduce_mag": scenario_reduce_mag,
    "reduce_flux": scenario_reduce_flux,
    "reduce_tkeep": scenario_reduce_tkeep,
}
