"""
Tests of the backend-independent parts of hipercam.plotting, the null
backend and (if PGPLOT is available) the PGPLOT backend.
"""

import os
import tempfile
import time
import unittest
from unittest import mock

import numpy as np

import hipercam as hcam
from hipercam import plotting
from hipercam.plotting import overlays, primitives, PanelSpec
from hipercam.plotting.buffers import SeriesData
from hipercam.plotting.layout import grid_shape, grid_position
from hipercam.plotting.scaling import ccd_image, ccd_levels, intensity_limits, level_scale
from hipercam.plotting.style import _CIS, Params, Symbol, LineStyle, rgb
from hipercam.tests import plotting_data as pdat

try:
    import trm.pgplot  # noqa: F401

    HAVE_PGPLOT = True
except ImportError:
    HAVE_PGPLOT = False

try:
    import pyqtgraph  # noqa: F401

    HAVE_PYQTGRAPH = True
except Exception:
    HAVE_PYQTGRAPH = False

BASELINES = os.path.join(
    os.path.dirname(__file__), "..", "..", "devtools", "plotting", "baselines"
)


class TestDeviceNames(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(plotting.parse_device("1/xs"), ("1", "xs"))
        self.assertEqual(plotting.parse_device("/xs"), ("", "xs"))
        self.assertEqual(plotting.parse_device("/NULL"), ("", "null"))
        self.assertEqual(plotting.parse_device("a/b/plot.png/png"), ("a/b/plot.png", "png"))
        self.assertEqual(plotting.parse_device("xs"), ("", "xs"))

    def test_backend_for(self):
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": ""}):
            self.assertEqual(plotting.backend_for("null"), "null")
            self.assertEqual(
                plotting.backend_for("xs"), plotting.DEFAULT_INTERACTIVE_BACKEND
            )
            self.assertEqual(plotting.backend_for("cps"), "pgplot")
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": "pgplot"}):
            self.assertEqual(plotting.backend_for("xs"), "pgplot")
            # /null is never overridden
            self.assertEqual(plotting.backend_for("null"), "null")

    def test_unknown_backend(self):
        with self.assertRaises(ValueError):
            plotting.open_device("/xs", backend="no-such-backend")

    def test_fallback(self):
        from hipercam.plotting.backends.null import NullDevice

        made = []

        def factory(*args):
            made.append(args)
            return NullDevice()

        plotting.register_backend("test-fallback", factory)
        broken = {"pyqtgraph": "no_such_module_for_test:factory"}
        with mock.patch.dict(plotting._BACKENDS, broken), mock.patch.object(
            plotting, "FALLBACK_BACKEND", "test-fallback"
        ), mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": ""}):
            with self.assertWarns(UserWarning):
                plotting.open_device("1/xs")
            self.assertEqual(len(made), 1)
            # no fallback if the backend was asked for explicitly
            with self.assertRaises(ImportError):
                plotting.open_device("1/xs", backend="pyqtgraph")

    def test_register_backend(self):
        calls = []

        def factory(spec, name, kind, width, height, title):
            calls.append((spec, name, kind, width, height, title))
            return plotting.backends.null.NullDevice()

        import hipercam.plotting.backends.null  # noqa: F401

        plotting.register_backend("test-backend", factory)
        dev = plotting.open_device("3/xs", 5, 4, "hello", backend="test-backend")
        self.assertIsInstance(dev, plotting.Device)
        self.assertEqual(calls, [("3/xs", "3", "xs", 5.0, 4.0, "hello")])
        # width without height is ignored
        plotting.open_device("3/xs", 5, 0, backend="test-backend")
        self.assertEqual(calls[-1][3:5], (0.0, 0.0))


class TestStyleLayout(unittest.TestCase):
    def test_rgb(self):
        self.assertEqual(rgb(2), _CIS[2])
        self.assertEqual(rgb("blue"), _CIS[4])
        self.assertEqual(rgb((0.1, 0.2, 0.3)), (0.1, 0.2, 0.3))
        # names from reduce files, as master's ctrans passes them on
        self.assertEqual(rgb("tab:blue"), (0.12156862745098039, 0.4666666666666667, 0.7058823529411765))

    def test_grid(self):
        self.assertEqual(grid_shape(5, 2), (2, 3))
        self.assertEqual(grid_shape(4, 2), (2, 2))
        self.assertEqual(grid_shape(1, 3), (3, 1))
        self.assertEqual([grid_position(i, 2) for i in range(4)],
                         [(0, 0), (1, 0), (0, 1), (1, 1)])


class TestOverlays(unittest.TestCase):
    def setUp(self):
        self.ca = pdat.make_ccdaper()

    def test_target_aperture(self):
        prims = overlays.aperture(self.ca["1"], "1", self.ca)
        circles = [p for p in prims if isinstance(p, primitives.Circle)]
        # target, 2 sky, 1 mask, 1 extra
        self.assertEqual(len(circles), 5)
        self.assertEqual(circles[0].ci, Params["aper.target.ci"])
        self.assertEqual(circles[1].ci, Params["aper.sky.ci"])
        self.assertEqual(circles[0].lw, Params["aper.lw"])
        dashed = [p for p in prims if getattr(p, "ls", 1) == LineStyle.DASHED]
        self.assertEqual(len(dashed), 4)
        (text,) = [p for p in prims if isinstance(p, primitives.Text)]
        self.assertEqual((text.x, text.y, text.fjust), (80.0 - 15.0, 60.0 - 15.0, 1.0))

    def test_reference_aperture(self):
        prims = overlays.aperture(self.ca["2"], "2", self.ca)
        circles = [p for p in prims if isinstance(p, primitives.Circle)]
        self.assertTrue(all(c.ci == Params["aper.reference.ci"] for c in circles))

    def test_link(self):
        prims = overlays.aperture(self.ca["3"], "3", self.ca)
        (arrow,) = [p for p in prims if isinstance(p, primitives.Arrow)]
        a3, a2 = self.ca["3"], self.ca["2"]
        d = np.hypot(a2.x - a3.x, a2.y - a3.y)
        ux, uy = (a2.x - a3.x) / d, (a2.y - a3.y) / d
        self.assertAlmostEqual(arrow.x1, a3.x + a3.rtarg * ux)
        self.assertAlmostEqual(arrow.y1, a3.y + a3.rtarg * uy)
        self.assertAlmostEqual(arrow.x2, a2.x - a2.rtarg * ux)
        self.assertAlmostEqual(arrow.y2, a2.y - a2.rtarg * uy)
        with self.assertRaises(ValueError):
            overlays.aperture(self.ca["3"], "3", None)

    def test_defects(self):
        prims = overlays.ccd_defects(pdat.make_ccddefect())
        markers = [p for p in prims if isinstance(p, primitives.Markers)]
        self.assertEqual(sorted(len(m.x) for m in markers), [1, 1])
        lines = [p for p in prims if isinstance(p, primitives.Polyline)]
        self.assertEqual(sorted(p.ls for p in lines), [LineStyle.SOLID, LineStyle.DASHED])
        texts = sorted(p.text for p in prims if isinstance(p, primitives.Text))
        self.assertEqual(texts, ["12", "46"])

    def test_compo_dash_dot(self):
        aper = self.ca["2"].copy()
        aper.compo = True
        circles = [p for p in overlays.aperture(aper) if isinstance(p, primitives.Circle)]
        self.assertTrue(all(c.ls == LineStyle.DOT_DASH for c in circles))

    def test_rect(self):
        r = primitives.rect(1, 2, 3, 4, ci=3)
        self.assertEqual(list(r.x), [1, 2, 2, 1, 1])
        self.assertEqual(list(r.y), [3, 3, 4, 4, 3])


class TestScaling(unittest.TestCase):
    def setUp(self):
        self.ccd = pdat.make_ccd()

    def test_modes(self):
        self.assertEqual(intensity_limits(self.ccd, "d", dlo=1, dhi=2), (1, 2))
        self.assertEqual(intensity_limits(self.ccd, "a"), (self.ccd.min(), self.ccd.max()))
        vmin, vmax = intensity_limits(self.ccd, "p", 5, 95)
        self.assertTrue(vmin < vmax)
        with self.assertRaises(ValueError):
            intensity_limits(self.ccd, "z")

    def test_swapped_region(self):
        a = intensity_limits(self.ccd, "p", 5, 95, 10, 200, 10, 150)
        b = intensity_limits(self.ccd, "p", 5, 95, 200, 10, 150, 10)
        self.assertEqual(a, b)

    def test_ccd_image(self):
        img = ccd_image(self.ccd)
        self.assertEqual([w.label for w in img.windows], ["E1", "F1"])
        self.assertEqual(img.windows[1].extent, (280.5, 480.5, 200.5, 360.5))
        self.assertIs(img.windows[0].data, self.ccd["E1"].data)
        copy = ccd_image(self.ccd, copy=True)
        self.assertIsNot(copy.windows[0].data, self.ccd["E1"].data)
        self.assertEqual(img.signature(), copy.signature())

    def test_ccd_levels(self):
        vmin, vmax = intensity_limits(self.ccd, "p", 5, 95)
        img = ccd_levels(self.ccd, vmin, vmax)
        self.assertEqual(img.signature()[:2], ccd_image(self.ccd).signature()[:2])
        lo, scale = level_scale(vmin, vmax)
        for wimg, wind in zip(img.windows, self.ccd.values()):
            self.assertEqual(wimg.data.dtype, np.uint8)
            self.assertEqual(wimg.data.shape, wind.data.shape)
            self.assertEqual(wimg.extent, wind.extent())
            ref = np.clip((wind.data.astype(np.float32) - lo) * scale, 0, 255)
            self.assertLessEqual(np.abs(wimg.data - ref.astype(np.uint8).astype(int)).max(), 1)
        # no limits (None) and equal limits do not fail
        ccd_levels(self.ccd, None, None)
        ccd_levels(self.ccd, 3.0, 3.0)

    def test_level_scale(self):
        self.assertEqual(level_scale(0.0, 255.0), (0.0, 1.0))
        self.assertEqual(level_scale(None, 5.0), (0.0, 255.0))
        self.assertEqual(level_scale(2.0, 2.0), (2.0, 255.0))
        lo, scale = level_scale(10.0, 5.0)
        self.assertEqual((lo, scale), (10.0, -51.0))


class TestSeriesData(unittest.TestCase):
    def test_append_trim(self):
        d = SeriesData(capacity=2)
        d.append(np.arange(5.0), np.arange(5.0) * 2, 0.1, Symbol.FILLED_CIRCLE)
        d.append([5.0, 6.0], [10.0, 12.0], [0.1, 0.2], [Symbol.CROSS, Symbol.CROSS])
        self.assertEqual(len(d), 7)
        self.assertTrue(d.monotonic)
        self.assertEqual(list(d.symb[-2:]), [5, 5])
        d.trim(2.5)
        self.assertEqual(list(d.t), [3.0, 4.0, 5.0, 6.0])
        self.assertEqual(list(d.f), [6.0, 8.0, 10.0, 12.0])
        self.assertEqual(d.visible_slice(4.0, 4.5), slice(0, 3))
        self.assertEqual(d.ntrimmed, 3)
        d.set([1.0], [1.0], 0, 17)
        self.assertEqual(d.ntrimmed, 0)

    def test_non_monotonic(self):
        d = SeriesData()
        d.append([1.0, 3.0, 2.0], [1, 2, 3], 0, 17)
        self.assertFalse(d.monotonic)
        self.assertEqual(d.visible_slice(0, 1), slice(0, 3))
        d.trim(2.0)
        self.assertEqual(list(d.t), [3.0, 2.0])
        d.set([1.0, 2.0], [1, 2], 0, 17)
        self.assertTrue(d.monotonic)


class TestNullBackend(unittest.TestCase):
    def test_everything(self):
        dev = plotting.open_device("/null")
        panels = dev.image_panels(["1", "2"], 2, 0, 10, 0, 10)
        panels[0].show_ccd(pdat.make_ccd(), 0, 1)
        panels[0].apertures(pdat.make_ccdaper())
        panels[1].defects(pdat.make_ccddefect())
        self.assertEqual(panels[0].cursor(1, 2), (1, 2, "q"))
        (xy,) = dev.xy_panels([PanelSpec("Y", 0, 1, 0, 1)], "X")
        s = xy.series(2, 3)
        s.append([1.0], [2.0], [0.1], [17])
        xy.set_limits(y2=4)
        dev.refresh()
        dev.idle(0)
        dev.close()


class TestReductionPlotter(unittest.TestCase):
    """Light curve axis logic, independent of any plot device."""

    def run_plotter(self, tkeep, nframes=400, ngroup=1, **kwargs):
        from hipercam.scripts.reduce import ReductionPlotter

        rf = pdat.make_rfile(**kwargs)
        plotter = ReductionPlotter(
            rf, ["1", "2"], 2, None, implot=False, lplot=True, psfplot=False, tkeep=tkeep,
            lcdevice="/null",
        )
        for results in pdat.make_results(nframes, ngroup):
            plotter.update(results)
        return plotter

    def test_time_axis(self):
        # 400 frames at 2 secs = 13.3 minutes; extend_x = 10
        p = self.run_plotter(0.0)
        for lim in p.limits.values():
            self.assertEqual(lim[:2], [0, 20.0])
        p = self.run_plotter(5.0)
        for lim in p.limits.values():
            self.assertEqual(lim[:2], [15.0, 20.0])
        # buffers were trimmed to the last 5 minutes (+1 for hysteresis)
        buf = p.buffers["light"][0][0]
        self.assertLess(buf.t[-1] - buf.t[0], 6.0)

    def test_magnitudes_inverted(self):
        p = self.run_plotter(0.0)
        y1, y2 = p.limits["light"][2:]
        self.assertGreater(y1, y2)
        fs = np.concatenate([np.array(b.f) for b, s in p.buffers["light"]])
        self.assertTrue(y2 <= fs.min() and fs.max() <= y1)

    def test_flux(self):
        p = self.run_plotter(0.0, linear=True, position=False, transmission=False,
                             seeing=False)
        self.assertEqual(list(p.panels), ["light"])
        y1, y2 = p.limits["light"][2:]
        self.assertLess(y1, y2)

    def test_everything_sent(self):
        p = self.run_plotter(0.0, ngroup=3)
        for pairs in p.buffers.values():
            for buf, series in pairs:
                self.assertEqual(buf.nsent, len(buf.t))
                self.assertFalse(getattr(buf, "rescaled", False))
        # transmission drops by 30% after 70% of the run, so its
        # normalisation will have been increased at the start
        self.assertTrue(all(100 * b.f[0] / b.fmax <= 110 for b, s in p.buffers["trans"]))


def write_frames(n=3):
    """Writes n synthetic frames and a list of them ('frames.lis') in the
    current directory."""
    names = []
    for i in range(n):
        m = pdat.make_mccd()
        m.head["TIMSTAMP"] = "2026-12-01T00:00:%02d.000" % i
        m.head["EXPTIME"] = 1.0
        m.write(f"f{i}.hcm")
        names.append(f"f{i}.hcm")
    with open("frames.lis", "w") as fout:
        fout.write("\n".join(names) + "\n")


#: rtplot arguments for the synthetic frames
RTPLOT_ARGS = [
    "source=hf", "width=0", "height=0", "flist=frames.lis", "trim=no", "ccd=0",
    "nx=2", "pause=0", "plotall=no", "bias=none", "dark=none", "flat=none",
    "fmap=none", "setup=no", "msub=no", "iset=p", "plo=5", "phi=99.5",
    "xlo=0.5", "xhi=512.5", "ylo=0.5", "yhi=384.5",
]


class TestProfit(unittest.TestCase):
    """Profile fits with the read noise estimated from the data (read < 0)."""

    def _ccd(self, peak, offset=0.0, sky=0.0, read=5.0, beta=2.5, fwhm=6.0):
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

    def _fit(self, ccd):
        from hipercam.fitting import Pfit

        fpar = Pfit("1", "E", 100.0, 100.0, 11.0, 6.0, 5.0)
        results, message = fpar.fit(ccd, "m", 6.0, 21.0, 50.0, 1.5, -1.0, 1.0, 4.0)
        self.assertIsNotNone(results)
        return message

    def test_bright_star(self):
        # broad wings fill the fit region: the read noise was once not measured
        for peak in (500.0, 30000.0):
            message = self._fit(self._ccd(peak))
            read = float(message.split("read = ")[1].split()[0].rstrip(","))
            self.assertLess(abs(read - 5.0), 0.5)

    def test_offset(self):
        # data with an un-subtracted bias level: the offset is removed
        message = self._fit(self._ccd(5000.0, offset=2000.0, sky=100.0))
        corr = float(message.split("bias correction of ")[1].rstrip("."))
        self.assertLess(abs(corr - 2000.0), 50.0)


class TestScripts(unittest.TestCase):
    """Runs scripts that plot with a '/null' device."""

    def setUp(self):
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)
        self.env = mock.patch.dict(os.environ, {"HIPERCAM_ENV": self.tmp.name})
        self.env.start()

    def tearDown(self):
        self.env.stop()
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def test_hplot(self):
        from hipercam.scripts.hplot import hplot

        pdat.make_mccd().write("syn.hcm")
        hplot(["hplot", "syn", "plotfile=syn.png", "ccd=0", "nx=2", "msub=yes",
               "iset=p", "plo=5", "phi=99", "xlo=0.5", "xhi=512.5", "ylo=0.5",
               "yhi=384.5"])
        self.assertTrue(os.path.getsize("syn.png") > 10000)

    def test_rtplot(self):
        from hipercam.scripts.rtplot import rtplot
        from hipercam import defect

        write_frames()
        md = defect.MccdDefect()
        md["1"] = pdat.make_ccddefect()
        md.write("syn.dft")
        rtplot(["rtplot", "device=/null", "defect=syn", "profit=no"] + RTPLOT_ARGS)

    def test_nrtplot_alias(self):
        # nrtplot runs rtplot, translating or dropping its own parameters
        import importlib

        nrt = importlib.import_module("hipercam.scripts.nrtplot")

        write_frames()
        with mock.patch.object(nrt, "rtplot") as rtplot:
            with self.assertWarns(FutureWarning):
                nrt.nrtplot(["nrtplot", "hf", "imwidth=5", "imheight=4", "tupdate=0.2",
                             "memory=yes", "cmap=hot"])
        rtplot.assert_called_once_with(["rtplot", "hf", "width=5", "height=4", "cmap=hot"])
        with self.assertWarns(FutureWarning):
            nrt.nrtplot(["nrtplot", "device=/null", "defect=none", "profit=no", "imwidth=0",
                         "imheight=0", "tupdate=0.2"]
                        + [a for a in RTPLOT_ARGS if not a.startswith(("width", "height"))])


@unittest.skipUnless(HAVE_PGPLOT, "needs trm.pgplot")
class TestPgplotBackend(unittest.TestCase):
    """Renders to PGPLOT's PNG driver. PGPLOT silently fails with long file
    names, so we work in a temporary directory with short relative names."""

    def setUp(self):
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)

    def tearDown(self):
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def test_images_match_baseline(self):
        import sys

        sys.path.insert(0, os.path.join(BASELINES, ".."))
        try:
            import scenarios
            import compare
        finally:
            sys.path.pop(0)
        scenarios.scenario_images("pgplot", ".")
        self.assertTrue(os.path.exists("images.png"))
        base = os.path.join(BASELINES, "images.png")
        if not os.path.exists(base):
            self.skipTest("baselines not available")
        a, b = compare.load(base), compare.load("images.png")
        self.assertEqual(a.shape, b.shape)
        # left half (CCD 1) should be essentially identical to the original
        # code; the right half differs only where the original leaked line
        # widths.
        half = a.shape[1] // 2
        self.assertLess(compare.diff_fraction(a[:, :half], b[:, :half]), 0.002)

    def test_reduce_matches_baseline(self):
        import sys

        sys.path.insert(0, os.path.join(BASELINES, ".."))
        try:
            import scenarios
            import compare
        finally:
            sys.path.pop(0)
        for name in ("reduce_mag", "reduce_tkeep"):
            base = os.path.join(BASELINES, name + ".png")
            if not os.path.exists(base):
                self.skipTest("baselines not available")
            getattr(scenarios, "scenario_" + name)("pgplot", ".")
            frac = compare.diff_fraction(compare.load(base), compare.load(name + ".png"))
            self.assertLess(frac, 0.001, name)

    def test_device_cursor_maps_panels(self):
        # pgcurs reports positions in the frame of the starting panel; the
        # device cursor maps them to the panel the cursor is over
        from hipercam.plotting.backends import pgplot_

        dev = plotting.open_device("c.png/png", 8, 4, backend="pgplot")
        dev.image_panels(["1", "2", "3"], 2, 0.5, 100.5, 0.5, 50.5)
        vx1, vx2, vy1, vy2 = pgplot_.pg.pgqvp(0)
        sx = 100.0 / (vx2 - vx1)  # data units per panel width
        sy = 50.0 / (vy2 - vy1)

        def at(x, y):
            return mock.patch.object(pgplot_.pg, "pgcurs", return_value=(x, y, "a"))

        with at(20.0, 30.0):
            self.assertEqual(dev.cursor(1.0, 1.0, 0), (0, 20.0, 30.0, "a"))
        # one panel to the right of panel 0 -> panel 1
        with at(20.0 + sx, 30.0):
            pid, x, y, key = dev.cursor(1.0, 1.0, 0)
        self.assertEqual(pid, 1)
        self.assertAlmostEqual(x, 20.0, 3)
        self.assertAlmostEqual(y, 30.0, 3)
        # one panel down from panel 1 -> panel 3, which does not exist: no change
        with at(20.0, 30.0 - sy):
            self.assertEqual(dev.cursor(1.0, 1.0, 1)[0], 1)
        # down and left from panel 1 -> panel 2
        with at(20.0 - sx, 30.0 - sy):
            pid, x, y, key = dev.cursor(1.0, 1.0, 1)
        self.assertEqual(pid, 2)
        self.assertAlmostEqual(x, 20.0, 3)
        self.assertAlmostEqual(y, 30.0, 3)
        with self.assertWarns(UserWarning):
            plotting.open_device("d.png/png", backend="pgplot").image_panels(
                ["1"], 1, 0.5, 100.5, 0.5, 50.5, cmap="hot"
            )

    def test_xy_replot(self):
        dev = plotting.open_device("lc.png/png", 8, 6, backend="pgplot")
        top, bottom = dev.xy_panels(
            [PanelSpec("Flux", 0, 10, 0, 1, 1.0), PanelSpec("X", 0, 10, -1, 1, 0.5)],
            "Time",
        )
        s = top.series(2, 3)
        s.append(np.arange(5.0), np.linspace(0.1, 0.9, 5), 0.05, 17)
        dev.refresh()
        self.assertEqual(s._ndrawn, 5)
        self.assertFalse(dev._dirty)
        top.set_limits(y2=2.0)
        self.assertTrue(dev._dirty)
        s.append([5.0], [1.5], [0.1], [5])
        dev.refresh()
        self.assertFalse(dev._dirty)
        self.assertEqual(s._ndrawn, 6)
        s.trim(2.0)
        self.assertEqual(s._ndrawn, 4)
        dev.close()
        self.assertTrue(os.path.getsize("lc.png") > 1000)


class TestOutbox(unittest.TestCase):
    def test_coalescing(self):
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        box.put(("open", "t", "1", "", 0, 0, False))
        box.put(("frame", "t", 0, "img1", 1, 2, True, ["a"]))
        box.put(("append", "t", 0, [1], [1], [0], [17]))
        box.put(("frame", "t", 0, None, None, None, False, ["b"]))
        box.put(("frame", "t", 1, "imgX", 1, 2, True, []))
        box.put(("frame", "t", 0, "img2", 3, 4, True, ["c"]))
        box.put(("frame", "t", 0, None, None, None, False, ["d"]))
        box.put(("limits", "t", 0, 0, 10, None, None))
        box.put(("limits", "t", 0, None, 20, 1, 2))
        msgs = [m for tag, m in box.get_all()]
        self.assertEqual([m[0] for m in msgs], ["open", "frame", "append", "frame", "limits"])
        # the newer image replaced the older one, keeping later overlays only
        self.assertEqual(msgs[1], ("frame", "t", 0, "img2", 3, 4, True, ["c", "d"]))
        self.assertEqual(msgs[3][3], "imgX")
        self.assertEqual(msgs[4], ("limits", "t", 0, 0, 20, 1, 2))

    def test_overlays_merge(self):
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        box.put(("xy_draw", "t", 0, True, ["a"]))
        box.put(("xy_draw", "t", 0, False, ["b"]))
        ((tag, msg),) = box.get_all()
        self.assertEqual(msg, ("xy_draw", "t", 0, True, ["a", "b"]))

    def test_tags_separate(self):
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        box.put(("frame", "t", 0, "a", 0, 1, True, []), tag=1)
        box.put(("frame", "t", 0, "b", 0, 1, True, []), tag=2)
        self.assertEqual(len(box.get_all()), 2)

    def test_wait_empty(self):
        import threading
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        got = []

        def consume():
            while True:
                item = box.get(timeout=2)
                if item is None:
                    return
                got.append(item)
                box.done()

        thread = threading.Thread(target=consume)
        thread.start()
        for n in range(5):
            box.put(("append", "t", n, [], [], [], []))
        self.assertTrue(box.wait_empty(5))
        self.assertEqual(len(got), 5)
        thread.join()


@unittest.skipUnless(HAVE_PYQTGRAPH, "needs pyqtgraph")
class TestQtBackend(unittest.TestCase):
    """The pyqtgraph backend, run on Qt's offscreen platform."""

    @classmethod
    def setUpClass(cls):
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

    def setUp(self):
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)

    def tearDown(self):
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def _load(self, path):
        import matplotlib.image as mpimg

        return mpimg.imread(path)

    def test_png(self):
        dev = plotting.open_device("im.png/png", 8, 4, backend="pyqtgraph")
        p1, p2 = dev.image_panels(["CCD 1", "CCD 2"], 2, 0.5, 512.5, 0.5, 384.5)
        mccd = pdat.make_mccd()
        p1.plot_ccd(mccd["1"], "p", 5, 99)
        p1.apertures(pdat.make_ccdaper())
        p2.plot_ccd(mccd["2"], "p", 5, 99)
        p2.defects(pdat.make_ccddefect())
        dev.close()
        img = self._load("im.png")
        self.assertEqual(img.shape[:2], (340, 680))
        # plenty of non-white (image) pixels
        self.assertGreater(np.mean(img[:, :, :3].sum(axis=2) < 2.9), 0.1)

    def test_svg(self):
        dev = plotting.open_device("lc.svg/svg", 6, 4)
        (panel,) = dev.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
        panel.series(2, 3).append(np.arange(10.0), np.linspace(0, 1, 10), 0.05, 17)
        dev.close()
        with open("lc.svg") as fin:
            self.assertIn("<svg", fin.read(1000))

    def test_reduction(self):
        from hipercam.scripts.reduce import ReductionPlotter

        rf = pdat.make_rfile()
        plotter = ReductionPlotter(rf, ["1", "2"], 2, None, implot=False, lplot=True,
                                   psfplot=False, tkeep=5.0, backend="pyqtgraph",
                                   lcdevice="lc.png/png")
        for results in pdat.make_results(300, 2):
            plotter.update(results)
        win = plotter.lcdev.transport.dispatcher.owners[plotter.lcdev.token]
        top = win.xy_panels[0].plot.getViewBox()
        plotter.close()
        (x1, x2), (y1, y2) = top.viewRange()
        self.assertEqual((x1, x2), (5.0, 10.0))
        self.assertTrue(top.state["yInverted"])
        self.assertTrue(os.path.getsize("lc.png") > 10000)

    def test_cursor(self):
        from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("9/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["CCD 1"], 1, 0.5, 512.5, 0.5, 384.5)
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        dev.refresh()
        win = dev.transport.dispatcher.windows["9"]

        def press():
            event = QtGui.QKeyEvent(
                QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_A,
                QtCore.Qt.KeyboardModifier.NoModifier, "a",
            )
            QtWidgets.QApplication.postEvent(win, event)

        QtCore.QTimer.singleShot(50, press)
        self.assertEqual(panel.cursor(100.0, 200.0), (100.0, 200.0, "a"))
        self.assertIsNone(win.active_cursor)
        dev.close()

    def _drag(self, vb, start, end, shift):
        """Drags with the left button across ViewBox 'vb' from data position
        'start' to 'end', with or without Shift held."""
        import pyqtgraph as pg
        from pyqtgraph.Qt import QtCore

        Qt = QtCore.Qt
        down = pg.Point(vb.mapFromView(QtCore.QPointF(*start)))
        up = pg.Point(vb.mapFromView(QtCore.QPointF(*end)))

        class Drag:
            def __init__(self, stage, pos, last):
                self.stage, self._pos, self._last = stage, pos, last

            def isStart(self):
                return self.stage == "start"

            def isFinish(self):
                return self.stage == "finish"

            def button(self):
                return Qt.MouseButton.LeftButton

            def modifiers(self):
                return (
                    Qt.KeyboardModifier.ShiftModifier if shift
                    else Qt.KeyboardModifier.NoModifier
                )

            def pos(self):
                return self._pos

            def lastPos(self):
                return self._last

            def buttonDownPos(self, button=None):
                return down

            def accept(self):
                pass

        vb.mouseDragEvent(Drag("start", down, down))
        vb.mouseDragEvent(Drag("finish", up, down))

    def _double_click(self, win, vb):
        from pyqtgraph.Qt import QtCore

        pos = vb.sceneBoundingRect().center()
        event = mock.Mock()
        event.double.return_value = True
        event.button.return_value = QtCore.Qt.MouseButton.LeftButton
        event.scenePos.return_value = pos
        win._mouse_clicked(event)

    def test_rect_zoom_images(self):
        # Shift+drag zooms all image panels of a window to a rectangle (kept
        # at equal X and Y scales); a plain drag pans; a double-click restores
        # the limits
        from pyqtgraph.Qt import QtWidgets

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("7/xs", 8, 4, backend="pyqtgraph")
        dev.image_panels(["CCD 1", "CCD 2"], 2, 0.5, 512.5, 0.5, 384.5)
        dev.refresh()
        QtWidgets.QApplication.processEvents()
        win = dev.transport.dispatcher.windows["7"]
        vb1, vb2 = (panel.plot.getViewBox() for panel in win.image_panels)

        self._drag(vb1, (100, 100), (200, 180), shift=True)
        (x1, x2), (y1, y2) = vb1.viewRange()
        # the rectangle is shown, one axis widened to keep the scales equal
        self.assertTrue(x1 <= 100.5 and x2 >= 199.5 and y1 <= 100.5 and y2 >= 179.5)
        self.assertLess(x2 - x1, 250)
        self.assertLess(y2 - y1, 200)
        self.assertEqual(vb2.viewRange(), vb1.viewRange())

        # plain drag pans: same size, shifted
        before = vb1.viewRange()
        self._drag(vb1, (150, 150), (140, 150), shift=False)
        (x1, x2), (y1, y2) = vb1.viewRange()
        self.assertAlmostEqual(x2 - x1, before[0][1] - before[0][0])
        self.assertAlmostEqual(x1, before[0][0] + 10)

        self._double_click(win, vb2)
        for vb in (vb1, vb2):
            (x1, x2), (y1, y2) = vb.viewRange()
            self.assertTrue(x1 <= 0.5 and x2 >= 512.5 and y1 <= 0.5 and y2 >= 384.5)
        dev.close()

    def test_rect_zoom_xy(self):
        # Shift+drag zooms an XY panel to a rectangle, the other panels of
        # the stack following in X; a double-click restores the limits
        from pyqtgraph.Qt import QtWidgets

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("6/xs", 6, 6, backend="pyqtgraph")
        dev.xy_panels(
            [PanelSpec("Flux", 0, 10, 0, 1), PanelSpec("FWHM", 0, 10, 0, 5)], "Time"
        )
        dev.refresh()
        QtWidgets.QApplication.processEvents()
        win = dev.transport.dispatcher.windows["6"]
        top, bottom = (panel.plot.getViewBox() for panel in win.xy_panels)

        self._drag(top, (2, 0.2), (5, 0.6), shift=True)
        (x1, x2), (y1, y2) = top.viewRange()
        for got, want in zip((x1, x2, y1, y2), (2, 5, 0.2, 0.6)):
            self.assertAlmostEqual(got, want, places=6)
        self.assertEqual(bottom.viewRange()[0], [x1, x2])
        self.assertEqual(bottom.viewRange()[1], [0.0, 5.0])

        self._double_click(win, bottom)
        self.assertEqual(top.viewRange(), [[0.0, 10.0], [0.0, 1.0]])
        self.assertEqual(bottom.viewRange(), [[0.0, 10.0], [0.0, 5.0]])
        dev.close()

    def test_close_shortcut(self):
        # Ctrl+W (Cmd+W on macOS) closes, i.e. hides, a window
        from pyqtgraph.Qt import QtCore, QtTest, QtWidgets

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("8/xs", backend="pyqtgraph")
        dev.image_panels(["CCD 1"], 1, 0.5, 512.5, 0.5, 384.5)
        dev.refresh()
        win = dev.transport.dispatcher.windows["8"]
        win.activateWindow()
        QtWidgets.QApplication.processEvents()
        self.assertTrue(win.isVisible())
        QtTest.QTest.keyClick(
            win, QtCore.Qt.Key.Key_W, QtCore.Qt.KeyboardModifier.ControlModifier
        )
        QtWidgets.QApplication.processEvents()
        self.assertTrue(win.closed)
        self.assertFalse(win.isVisible())
        dev.close()

    def _key(self, win, char):
        from pyqtgraph.Qt import QtCore, QtGui

        win.keyPressEvent(
            QtGui.QKeyEvent(
                QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_Space,
                QtCore.Qt.KeyboardModifier.NoModifier, char,
            )
        )

    def test_device_cursor_and_events(self):
        # the device cursor reports the panel the mouse is over; key presses
        # with no cursor active are queued for Device.events
        from pyqtgraph.Qt import QtCore

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("4/xs", backend="pyqtgraph")
        panels = dev.image_panels(["1", "2"], 2, 0.5, 512.5, 0.5, 384.5)
        for panel, ccd in zip(panels, pdat.make_mccd().values()):
            panel.plot_ccd(ccd, "p", 5, 99)
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["4"]
        self.assertTrue(dev.live_events)
        vb = win.image_panels[1].plot.getViewBox()
        target = vb.mapViewToScene(QtCore.QPointF(200.0, 100.0))

        def act():
            win._mouse_moved(target)
            self._key(win, "x")

        QtCore.QTimer.singleShot(50, act)
        pid, x, y, key = dev.cursor(10.0, 10.0, 0)
        # (the layout may still be settling, so allow a few pixels)
        self.assertEqual((pid, key), (1, "x"))
        self.assertLess(abs(x - 200.0), 5)
        self.assertLess(abs(y - 100.0), 5)

        # no cursor active: the key is queued, and collected once
        self.assertEqual(dev.events(), [])
        self._key(win, " ")
        events = dev.events()
        self.assertEqual(len(events), 1)
        self.assertEqual((events[0][0], events[0][3]), (1, " "))
        self.assertLess(abs(events[0][1] - 200.0), 5)
        self.assertEqual(dev.events(), [])
        dev.close()

    def test_colour_map(self):
        from hipercam.plotting import cmaps
        from hipercam.plotting.qt.fastitems import FastImageItem

        self.assertIs(cmaps.lut("Greys"), cmaps.GREY)
        self.assertIs(cmaps.lut(None), cmaps.GREY)
        with self.assertRaises(ValueError):
            cmaps.lut("no-such-map")
        hot = cmaps.lut("hot")
        self.assertEqual(hot.shape, (256, 3))
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("7/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["1"], 1, 0.5, 512.5, 0.5, 384.5, cmap="hot")
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        dev.transport.sync()
        view = dev.transport.dispatcher.windows["7"].image_panels[0]
        item = [i for i in view.images if isinstance(i, FastImageItem)][0]
        self.assertTrue(np.array_equal(item.lut, cmaps.to_argb32(hot)))
        dev.close()

    def test_rtplot_profile_fits(self):
        # targets in two CCDs, a one-off fit with the space bar, the radial
        # profile and FWHM history plots
        from hipercam.plotting.qt import client
        from hipercam.scripts.rtplot import rtplot

        write_frames(4)
        clicks = iter([(0, 81.0, 61.0, "a"), (1, 340.0, 260.0, " "), (0, 400.0, 300.0, "a"),
                       (0, 0.0, 0.0, "q")])
        calls = []
        real_events = client.QtDevice.events

        def events(dev):
            calls.append(real_events(dev))
            return [(1, 79.0, 59.0, " ")] if len(calls) == 2 else []

        env = {"HIPERCAM_PLOT_INPROCESS": "1", "HIPERCAM_PLOT_NOHOLD": "1",
               "HIPERCAM_ENV": self.tmp.name}
        with mock.patch.dict(os.environ, env), \
             mock.patch.object(client.QtDevice, "cursor", lambda *args: next(clicks)), \
             mock.patch.object(client.QtDevice, "events", events), \
             mock.patch("builtins.print") as printed:
            rtplot(["rtplot", "device=11/xs", "defect=none", "cmap=viridis", "profit=yes",
                    "fdevice=12/xs", "fwdevice=13/xs", "fwnmax=2", "fwymax=2",
                    "fwhm=5"] + RTPLOT_ARGS)
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        self.assertIn("2 targets selected", out)
        self.assertIn("no target added", out)  # the miss
        self.assertIn("one-off profile fit", out)
        # the targets are in different CCDs, so no angle
        self.assertNotIn("From target 1 to 2", out)
        self.assertEqual(calls[0], [])  # the real message path works
        windows = client._inprocess[False].dispatcher.windows
        self.assertEqual(len(windows["12"].xy_panels), 2)  # one per target
        (fwhm,) = windows["13"].xy_panels
        self.assertEqual([len(s.data) for s in fwhm.series], [4, 4])
        self.assertAlmostEqual(fwhm.series[0].data.f[-1], 3.9, 1)
        # scrolled along by one frame; Y extended to show FWHMs > fwymax
        (x1, x2), (y1, y2) = fwhm.plot.getViewBox().viewRange()
        self.assertEqual((x1, x2), (1.0, 5.0))
        self.assertGreater(y2, 4.87)
        # new windows take the shapes suited to the plots
        from hipercam.scripts.rtplot import FIT_SIZE, FWHM_SIZE

        for name, (w, h) in (("12", FIT_SIZE), ("13", FWHM_SIZE)):
            self.assertAlmostEqual(windows[name].width() / windows[name].height(), w / h, 2)

    def test_rtplot_angle(self):
        # two targets in the same CCD: the angle between them is reported
        from hipercam.scripts.rtplot import rtplot

        write_frames(2)
        clicks = iter([(0, 81.0, 61.0, "a"), (0, 340.0, 260.0, "a"), (0, 0.0, 0.0, "q")])
        env = {"HIPERCAM_PLOT_INPROCESS": "1", "HIPERCAM_PLOT_NOHOLD": "1",
               "HIPERCAM_ENV": self.tmp.name}
        from hipercam.plotting.qt import client

        with mock.patch.dict(os.environ, env), \
             mock.patch.object(client.QtDevice, "cursor", lambda *args: next(clicks)), \
             mock.patch("builtins.print") as printed:
            rtplot(["rtplot", "device=11/xs", "defect=none", "profit=yes",
                    "fdevice=12/xs", "fwdevice=13/xs", "fwnmax=10", "fwhm=5"] + RTPLOT_ARGS)
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        self.assertIn("From target 1 to 2", out)

    def test_limits_keep_zoom(self):
        # setting X limits or panning keeps the user's zoom in Y and X
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("14/xs", backend="pyqtgraph", default_size=(6, 3))
        (panel,) = dev.xy_panels([PanelSpec("y", 0, 10, 0, 100)], "x")
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["14"]
        self.assertAlmostEqual(win.width() / win.height(), 2.0, 2)
        vb = win.xy_panels[0].plot.getViewBox()
        vb.setRange(xRange=(2, 4), yRange=(20, 30), padding=0)  # user zoom
        panel.set_limits(x1=5, x2=15)
        dev.transport.sync()
        self.assertEqual(vb.viewRange(), [[5.0, 15.0], [20.0, 30.0]])
        vb.setRange(xRange=(6, 8), padding=0)
        panel.pan(3)
        dev.transport.sync()
        self.assertEqual(vb.viewRange()[0], [9.0, 11.0])
        dev.close()
        # an existing window keeps its size
        win.resize(500, 400)
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("14/xs", backend="pyqtgraph", default_size=(6, 3))
        dev.transport.sync()
        self.assertEqual((win.width(), win.height()), (500, 400))
        dev.close()

    def test_minmax_decimate(self):
        from hipercam.plotting.qt.fastitems import minmax_decimate

        t = np.arange(1005.0)
        f = np.sin(t / 30)
        f[500] = 10.0
        f[700] = -10.0
        td, fd = minmax_decimate(t, f, 100)
        self.assertLessEqual(len(td), 2 * 100 + 10)
        self.assertEqual(fd.max(), 10.0)
        self.assertEqual(fd.min(), -10.0)
        self.assertTrue(np.all(np.diff(td) > 0))  # order kept
        self.assertEqual(list(td[-5:]), [1000.0, 1001.0, 1002.0, 1003.0, 1004.0])
        self.assertEqual(minmax_decimate(t[:50], f[:50], 100)[0].size, 50)

    def test_stride_slice(self):
        from hipercam.plotting.qt.fastitems import stride_slice

        self.assertEqual(stride_slice(50, 7, 100), slice(0, 50, 1))
        # step: the smallest power of two leaving at most nmax
        sl = stride_slice(1000, 0, 100)
        self.assertEqual(sl.step, 16)
        self.assertLessEqual(len(range(1000)[sl]), 100)
        # anchored on the absolute index: the same points as the range moves
        a = set(range(1000)[stride_slice(1000, 0, 100)])
        b = {i + 37 for i in range(1000)[stride_slice(1000, 37, 100)]}
        self.assertTrue(all(i % 16 == 0 for i in a | b))
        self.assertEqual(a & set(range(37, 1000)), b & set(range(1000)))

    def test_argb_kernel(self):
        from hipercam.plotting.qt.fastitems import _to_argb

        from hipercam.plotting.qt.fastitems import GREY_ARGB

        img = np.array([[0.0, 50.0, 100.0, 200.0, np.nan]], dtype=np.float32)
        out = np.empty((1, 5), dtype=np.uint32)
        _to_argb(img, 1, 1, np.float32(0.0), np.float32(2.55), GREY_ARGB, out)
        grey = out & 0xFF
        # low white, high black, NaN black
        self.assertEqual(list(grey[0]), [255, 128, 0, 0, 0])
        self.assertTrue(np.all(out >> 24 == 0xFF))
        out2 = np.empty((1, 3), dtype=np.uint32)
        _to_argb(img, 1, 2, np.float32(0.0), np.float32(2.55), GREY_ARGB, out2)
        self.assertEqual(list(out2[0] & 0xFF), [255, 0, 0])
        # an arbitrary colour table
        lut = np.arange(256, dtype=np.uint32) * 7
        _to_argb(img, 1, 1, np.float32(0.0), np.float32(2.55), lut, out)
        self.assertEqual(list(out[0]), [0, 127 * 7, 255 * 7, 255 * 7, 255 * 7])

    def test_argb_cpp(self):
        from hipercam.plotting.qt import fastitems

        self.assertTrue(fastitems.HAVE_CPP, "C++ extension _display_cpp not built")
        lut = fastitems.GREY_ARGB
        rng = np.random.default_rng(2)
        img = rng.normal(500, 200, (300, 401)).astype(np.float32)
        for s in (1, 3):
            shape = ((300 + s - 1) // s, (401 + s - 1) // s)
            out = np.empty(shape, dtype=np.uint32)
            fastitems._to_argb(img, s, s, np.float32(100.0), np.float32(0.5), lut, out)
            ref = np.clip(255.0 - (img[::s, ::s] - 100.0) * 0.5, 0, 255).astype(int)
            self.assertLessEqual(np.abs((out & 0xFF).astype(int) - ref).max(), 1)
        with self.assertRaises(TypeError):
            fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut, np.empty((300, 401), np.int32))
        with self.assertRaises(RuntimeError):
            fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut, np.empty((3, 4), np.uint32))
        with self.assertRaises(RuntimeError):
            fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut[:10], np.empty((300, 401), np.uint32))

    def test_levels_kernel(self):
        # colour table indices, then the table, must give exactly the pixels
        # that converting the intensities directly does, in C++ and numpy
        from hipercam.plotting import scaling
        from hipercam.plotting.qt import fastitems

        rng = np.random.default_rng(4)
        img = rng.normal(500, 200, (301, 402)).astype(np.float32)
        img[0, :3] = [np.nan, np.inf, -np.inf]
        lut = np.arange(256, dtype=np.uint32) * 7 + 3
        np_levels = scaling._to_levels.__module__ == scaling.__name__
        for vmin, vmax in ((100.0, 900.0), (900.0, 100.0)):
            lo, scale = level_scale(vmin, vmax)
            levels = scaling._to_levels(img, lo, scale)
            self.assertEqual(levels.dtype, np.uint8)
            if not np_levels:
                v = np.nan_to_num((img - lo) * scale, nan=255.0)
                ref = np.clip(v, 0.0, 255.0).astype(np.uint8)
                self.assertTrue(np.array_equal(levels, ref))
            for s in (1, 3):
                shape = ((301 + s - 1) // s, (402 + s - 1) // s)
                direct = np.empty(shape, dtype=np.uint32)
                via = np.empty(shape, dtype=np.uint32)
                fastitems._to_argb(img, s, s, lo, scale, lut, direct)
                fastitems._levels_to_argb(levels, s, s, lut, via)
                self.assertTrue(np.array_equal(direct, via))

    def test_image_orientation(self):
        # high values (black) at the top, row 0 at the bottom
        from hipercam.window import Window, Winhead
        from hipercam.group import Group
        from hipercam.ccd import CCD

        data = np.repeat(np.linspace(0, 1, 100, dtype=np.float32)[:, None], 100, axis=1)
        winds = Group(Window)
        winds["E"] = Window(Winhead(1, 1, 100, 100, 1, 1, "LL"), data)
        ccd = CCD(winds, 100, 100)
        dev = plotting.open_device("o.png/png", 4, 4, backend="pyqtgraph")
        (panel,) = dev.image_panels([""], 1, 0.5, 100.5, 0.5, 100.5)
        panel.show_ccd(ccd, 0.0, 1.0)
        dev.close()
        img = self._load("o.png")[:, :, :3].sum(axis=2)
        col = img[:, img.shape[1] // 2]
        dark = np.where(col < 0.3)[0]
        light = np.where(col > 2.7)[0]
        self.assertLess(dark.mean(), light.mean())  # dark rows nearer the top

    def test_zoom_resamples(self):
        from hipercam.plotting.qt.fastitems import FastImageItem

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("8/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["big"], 1, 0.5, 2048.5, 0.5, 1024.5)
        panel.show_ccd(pdat.make_fullframe_ccd(), 0.0, 3000.0)
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["8"]
        win.resize(400, 300)
        dev.transport.sync()
        view = win.image_panels[0]
        items = [i for i in view.images if isinstance(i, FastImageItem)]
        self.assertTrue(items)
        self.assertGreater(max(items[0].strides), 1)
        view.plot.getViewBox().setRange(xRange=(1, 50), yRange=(1, 40), padding=0)
        dev.transport.sync()
        self.assertEqual(items[0].strides, (1, 1))
        dev.close()

    def test_sample_image(self):
        from hipercam.plotting.qt.client import sample_image

        image = ccd_levels(pdat.make_fullframe_ccd(), 0.0, 3000.0)
        # no scale yet: the image itself
        self.assertEqual(sample_image(image, None, None), (image, None))
        # screen pixels smaller than data pixels: no sampling needed
        self.assertEqual(sample_image(image, 0.5, 0.5), (image, None))
        # 4.7 and 2.2 data pixels per device pixel: every 4th and 2nd
        sampled, steps = sample_image(image, 4.7, 2.2)
        self.assertEqual(steps, ((2, 4),) * 4)
        for wsamp, wimg in zip(sampled.windows, image.windows):
            self.assertTrue(np.array_equal(wsamp.data, wimg.data[::2, ::4]))
            self.assertTrue(wsamp.data.flags.c_contiguous)
            self.assertEqual((wsamp.label, wsamp.extent), (wimg.label, wimg.extent))
        self.assertEqual((sampled.nxtot, sampled.nytot), (image.nxtot, image.nytot))

    def test_sampled_image_draws_same(self):
        # an image sampled by the client at the panel's scale must give the
        # same screen pixels as the whole image sampled by the server
        from hipercam.plotting.qt.client import sample_image
        from hipercam.plotting.qt.fastitems import FastImageItem

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("8/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["big"], 1, 0.5, 2048.5, 0.5, 1024.5)
        ccd = pdat.make_fullframe_ccd()
        win = dev.transport.dispatcher.windows["8"]
        for size in ((400, 300), (900, 700)):
            win.resize(*size)
            panel.show_ccd(ccd, 0.0, 3000.0)
            dev.transport.sync()
            view = win.image_panels[0]
            items = [i for i in view.images if isinstance(i, FastImageItem)]
            full = [item.buf.copy() for item in items]
            self.assertGreater(max(items[0].strides), 1)
            ux, uy = view.vb.viewPixelSize()
            dpr = win.devicePixelRatioF()
            sampled, steps = sample_image(ccd_levels(ccd, 0.0, 3000.0), ux / dpr, uy / dpr)
            self.assertIsNotNone(steps)
            view.resample(sampled)
            dev.transport.sync()
            items = [i for i in view.images if isinstance(i, FastImageItem)]
            for item, buf in zip(items, full):
                self.assertEqual(item.strides, (1, 1))
                self.assertTrue(np.array_equal(item.buf, buf))
        dev.close()

    def test_context_menu_numpy_limits(self):
        # numpy limits once left numpy bools in the ViewBox state, which PyQt
        # rejected when the right-click menu was raised (no menu appeared)
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("8/xs", backend="pyqtgraph")
        lo, hi = np.float64(0.5), np.float64(100.5)
        dev.image_panels(["CCD"], 1, lo, hi, hi, lo)
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["8"]
        vb = win.image_panels[0].vb
        self.assertIs(type(vb.state["yInverted"]), bool)
        vb.menu.updateState()
        (panel,) = dev.xy_panels([PanelSpec("f", lo, hi, hi, lo)], "t")
        dev.transport.sync()
        vb = win.xy_panels[0].vb
        self.assertIs(type(vb.state["yInverted"]), bool)
        vb.menu.updateState()
        dev.close()

    def test_linked_image_panels(self):
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("6/xs", backend="pyqtgraph")
        panels = dev.image_panels(["1", "2", "3"], 2, 0.5, 512.5, 0.5, 384.5)
        mccd = pdat.make_mccd(nccd=3)
        for panel, ccd in zip(panels, mccd.values()):
            panel.plot_ccd(ccd, "p", 5, 99)
        dev.transport.sync()
        views = [p.plot.getViewBox() for p in dev.transport.dispatcher.windows["6"].image_panels]
        views[1].setRange(xRange=(100, 200), yRange=(50, 150), padding=0)
        (x1, x2), (y1, y2) = views[1].viewRange()
        for vb in (views[0], views[2]):
            (a1, a2), (b1, b2) = vb.viewRange()
            self.assertAlmostEqual(a1, x1, 3)
            self.assertAlmostEqual(a2, x2, 3)
            self.assertAlmostEqual(b1, y1, 3)
            self.assertAlmostEqual(b2, y2, 3)
        views[2].translateBy(x=30, y=-20)
        self.assertAlmostEqual(views[0].viewRange()[0][0], x1 + 30, 3)
        self.assertAlmostEqual(views[1].viewRange()[1][0], y1 - 20, 3)
        dev.close()

    def test_window_labels_hidden_out_of_view(self):
        from hipercam.plotting.qt.scene import FreeText

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("5/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["1"], 1, 0.5, 512.5, 0.5, 384.5)
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        dev.transport.sync()
        view = dev.transport.dispatcher.windows["5"].image_panels[0]
        labels = {lab.item.text(): lab for lab in view.static if isinstance(lab, FreeText)}
        self.assertEqual(sorted(labels), ["E1", "F1"])
        self.assertTrue(all(lab.item.isVisible() for lab in labels.values()))
        # zoom on window F1 (lower-left corner at 280.5, 200.5): E1's corner
        # (20.5, 10.5) goes out of view
        vb = view.plot.getViewBox()
        vb.setRange(xRange=(250, 480), yRange=(180, 360), padding=0)
        dev.transport.sync()  # the view updates its transform when painting
        self.assertFalse(labels["E1"].item.isVisible())
        self.assertTrue(labels["F1"].item.isVisible())
        view.reset_range()
        dev.transport.sync()
        self.assertTrue(labels["E1"].item.isVisible())
        dev.close()

    def test_server(self):
        import hipercam.plotting.qt.client as client

        sockdir = tempfile.mkdtemp(dir="/tmp" if os.path.isdir("/tmp") else None)
        env = {"HIPERCAM_PLOT_DIR": sockdir, "HIPERCAM_PLOT_INPROCESS": ""}
        with mock.patch.dict(os.environ, env):
            saved, client._socket = client._socket, None
            try:
                dev = plotting.open_device("3/xs", 6, 4, "test", backend="pyqtgraph")
                (panel,) = dev.image_panels(["CCD 1"], 1, 0.5, 512.5, 0.5, 384.5)
                ccd = pdat.make_ccd()
                for n in range(10):
                    panel.plot_ccd(ccd, "p", 5, 99)
                    panel.apertures(pdat.make_ccdaper())
                    dev.refresh()
                transport = dev.transport
                self.assertEqual(transport.sync(), ("sync",))
                path = os.path.abspath("server.png")
                self.assertEqual(transport.call(("save", dev.token, path)), ("saved", path))
                self.assertTrue(os.path.getsize(path) > 10000)
                dev.close()
                # a second device re-uses the server and the window
                dev = plotting.open_device("3/xs", backend="pyqtgraph")
                self.assertIs(dev.transport, transport)
                dev.close()

                # once the server has reported the panel's scale, large
                # images are sent sampled; closing sends the last one in full
                dev = plotting.open_device("3/xs", 4, 3, "test", backend="pyqtgraph")
                (panel,) = dev.image_panels(["big"], 1, 0.5, 2048.5, 0.5, 1024.5)
                big = pdat.make_fullframe_ccd()
                deadline = time.monotonic() + 10
                while panel._scale == (None, None) and time.monotonic() < deadline:
                    time.sleep(0.05)
                self.assertIsNotNone(panel._scale[0])
                panel.show_ccd(big, 0.0, 3000.0)
                self.assertIsNotNone(panel._steps)
                self.assertTrue(all(max(step) > 1 for step in panel._steps))
                before = transport.call(("stats",))[1]["resamples"]
                dev.close()
                self.assertIsNone(panel._steps)
                self.assertEqual(transport.call(("stats",))[1]["resamples"], before + 1)
            finally:
                self.assertTrue(client.stop_server())
                client._socket = saved
                import shutil

                shutil.rmtree(sockdir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
