"""
Tests of the backend-independent parts of hipercam.plotting, the null
backend and (if PGPLOT is available) the PGPLOT backend.
"""

import os
import tempfile
import unittest
from unittest import mock

import numpy as np

import hipercam as hcam
from hipercam import plotting
from hipercam.plotting import overlays, primitives, PanelSpec
from hipercam.plotting.buffers import SeriesData
from hipercam.plotting.layout import grid_shape, grid_position
from hipercam.plotting.scaling import ccd_image, intensity_limits
from hipercam.plotting.style import Params, Symbol, LineStyle, rgb
from hipercam.tests import plotting_data as pdat

try:
    import trm.pgplot  # noqa: F401

    HAVE_PGPLOT = True
except ImportError:
    HAVE_PGPLOT = False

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
        self.assertEqual(rgb(2), hcam.CIS[2])
        self.assertEqual(rgb("blue"), hcam.CIS[4])
        self.assertEqual(rgb((0.1, 0.2, 0.3)), (0.1, 0.2, 0.3))

    @unittest.skipUnless(HAVE_PGPLOT, "needs trm.pgplot")
    def test_pgp_params_shared(self):
        self.assertIs(hcam.pgp.Params, Params)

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


if __name__ == "__main__":
    unittest.main()
