"""
Tests of the backend-independent parts of hipercam.plotting, the null
backend and (if PGPLOT is available) the PGPLOT backend.
"""

import importlib
import os
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock

import numpy as np

from hipercam import plotting
from hipercam.plotting import overlays, primitives, PanelSpec
from hipercam.plotting.buffers import SeriesData
from hipercam.plotting.layout import grid_shape, grid_position
from hipercam.plotting.scaling import ccd_image, ccd_levels, intensity_limits, level_scale
from hipercam.plotting.style import COLOURS, Params, Symbol, LineStyle, rgb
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

#: patch target that draws Qt windows in the test's own process
INPROCESS = "hipercam.plotting.qt.client.INPROCESS"


class TestImports(unittest.TestCase):
    """What importing hipercam.plotting loads."""

    def test_no_qt(self):
        # importing hipercam.plotting loads no Qt; backends load when used.
        # (It does load pyplot, through hipercam.scripts, until 'import
        # hipercam' stops importing every script.)
        code = (
            "import sys, hipercam.plotting; "
            "print(sorted(m for m in sys.modules "
            "if m.split('.')[0] in ('pyqtgraph', 'PySide6', 'PyQt5', 'PyQt6')))"
        )
        out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                             text=True, check=True).stdout
        self.assertEqual(out.strip(), "[]")


class TestBackendChoice(unittest.TestCase):
    """How open_figure picks a backend; factories are replaced by a recorder."""

    def setUp(self):
        from hipercam.plotting.backends.null import NullFigure

        self.calls = []

        def factory(name):
            def make(title, geometry, plotfile, default_size):
                self.calls.append((name, title, geometry, plotfile, default_size))
                return NullFigure()

            return make

        self.factory = factory
        patches = [
            mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": ""}),
            mock.patch.object(plotting, "_load_backend", factory),
        ]
        for patch in patches:
            patch.start()
            self.addCleanup(patch.stop)

    def last(self):
        return self.calls[-1][0]

    def test_file_type(self):
        self.assertEqual(plotting.file_type("a/b.c/plot.PNG"), "png")
        with self.assertRaises(ValueError):
            plotting.file_type("plot")

    def test_auto(self):
        plotting.open_figure("t")
        self.assertEqual(self.last(), plotting.DEFAULT_BACKEND)
        plotting.open_figure("t", plotfile="p.svg")
        self.assertEqual(self.last(), plotting.DEFAULT_BACKEND)
        # file types the default backend cannot write
        plotting.open_figure("t", plotfile="p.ps")
        self.assertEqual(self.last(), plotting.FALLBACK_BACKEND)

    def test_choice(self):
        plotting.open_figure("t", backend="null")
        self.assertEqual(self.last(), "null")
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": "PGPLOT"}):
            plotting.open_figure("t")
            self.assertEqual(self.last(), "pgplot")
            # an explicit backend beats the environment
            plotting.open_figure("t", backend="null")
            self.assertEqual(self.last(), "null")

    def test_bad_arguments(self):
        with self.assertRaises(ValueError):
            plotting.open_figure("t", backend="no-such-backend")
        with self.assertRaises(ValueError):
            plotting.open_figure("")

    def test_geometry(self):
        plotting.open_figure("hello", (5, 4), "p.png", default_size=(6, 3))
        self.assertEqual(
            self.calls[-1][1:], ("hello", (5.0, 4.0, None, None), "p.png", (6.0, 3.0))
        )
        # width without height is ignored
        plotting.open_figure("hello", (5, 0))
        self.assertEqual(self.calls[-1][2], (0.0, 0.0, None, None))
        plotting.open_figure("hello")
        self.assertEqual(self.calls[-1][2:4], ((0.0, 0.0, None, None), None))
        # positions, both or neither
        plotting.open_figure("hello", (5, 4, 100.4, 50))
        self.assertEqual(self.calls[-1][2], (5.0, 4.0, 100, 50))
        plotting.open_figure("hello", (0, 0, 100, None))
        self.assertEqual(self.calls[-1][2], (0.0, 0.0, None, None))
        with self.assertRaises(ValueError):
            plotting.open_figure("hello", (5, 4, 100))

    def test_fallback(self):
        def load(name):
            if name == plotting.DEFAULT_BACKEND:
                raise ImportError("not here")
            return self.factory(name)

        with mock.patch.object(plotting, "_load_backend", load):
            with self.assertWarns(UserWarning):
                plotting.open_figure("t")
            self.assertEqual(self.last(), plotting.FALLBACK_BACKEND)
            # no fallback if the backend was asked for explicitly, or for a
            # file type the fallback cannot write
            with self.assertRaises(ImportError):
                plotting.open_figure("t", backend=plotting.DEFAULT_BACKEND)
            with self.assertRaises(ImportError):
                plotting.open_figure("t", plotfile="p.svg")

    def test_backends_exist(self):
        # every backend's factory is where _BACKENDS says
        for name, target in plotting._BACKENDS.items():
            module, attr = target.split(":")
            if name == "pgplot" and not HAVE_PGPLOT:
                continue
            if name == "pyqtgraph" and not HAVE_PYQTGRAPH:
                continue
            self.assertTrue(callable(getattr(importlib.import_module(module), attr)))


class TestStyleLayout(unittest.TestCase):
    def test_rgb(self):
        # hipercam's own colours take precedence over matplotlib's
        self.assertEqual(rgb("blue"), COLOURS["blue"])
        self.assertNotEqual(rgb("pink"), (1.0, 0.7529411764705882, 0.796078431372549))
        with self.assertRaises(ValueError):
            rgb(2)
        with self.assertRaises(ValueError):
            rgb("nonsense")
        # every colour in the style table is one
        for key, value in Params.items():
            if key.endswith(".col"):
                self.assertEqual(len(rgb(value)), 3)
        self.assertEqual(rgb((0.1, 0.2, 0.3)), (0.1, 0.2, 0.3))
        # names from reduce files, as ctrans passes them on
        self.assertEqual(rgb("tab:blue"), (0.12156862745098039, 0.4666666666666667, 0.7058823529411765))

    def test_font_scale(self):
        # HIPERCAM_PLOT_FSCALE scales the font sizes only
        code = (
            "from hipercam.plotting.style import Params; "
            "print({k: v for k, v in Params.items() if isinstance(v, (int, float))})"
        )
        env = dict(os.environ, HIPERCAM_PLOT_FSCALE="2")
        out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                             text=True, check=True, env=env).stdout
        scaled = eval(out)
        self.assertTrue(any(k.endswith(".fs") for k in scaled))
        for key, value in scaled.items():
            factor = 2 if key.endswith(".fs") else 1
            self.assertAlmostEqual(value, factor * Params[key], msg=key)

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
        self.assertEqual(circles[0].col, Params["aper.target.col"])
        self.assertEqual(circles[1].col, Params["aper.sky.col"])
        self.assertEqual(circles[0].lw, Params["aper.lw"])
        dashed = [p for p in prims if getattr(p, "ls", 1) == LineStyle.DASHED]
        self.assertEqual(len(dashed), 4)
        (text,) = [p for p in prims if isinstance(p, primitives.Text)]
        self.assertEqual((text.x, text.y, text.fjust), (80.0 - 15.0, 60.0 - 15.0, 1.0))
        self.assertEqual((text.fs, text.bold), (Params["aper.label.fs"], True))

    def test_reference_aperture(self):
        prims = overlays.aperture(self.ca["2"], "2", self.ca)
        circles = [p for p in prims if isinstance(p, primitives.Circle)]
        self.assertTrue(all(c.col == Params["aper.reference.col"] for c in circles))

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
        self.assertEqual(
            sorted(m.ms for m in markers),
            [Params["defect.point.moderate.ms"], Params["defect.point.severe.ms"]],
        )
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
        r = primitives.rect(1, 2, 3, 4, col="green")
        self.assertEqual(r.col, "green")
        self.assertEqual(list(r.x), [1, 2, 2, 1, 1])
        self.assertEqual(list(r.y), [3, 3, 4, 4, 3])


def stored_defaults(command, names):
    """The stored defaults of a command's parameters (in HIPERCAM_ENV)."""
    from hipercam.cline import Cline

    with Cline("HIPERCAM_ENV", ".hipercam", command, []) as cl:
        for name in names:
            cl.register(name, Cline.LOCAL, Cline.HIDE)
        return [cl.retrieve_value(name) for name in names]


class TestWindowMemory(unittest.TestCase):
    """Storing window geometries as a command's defaults."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        patch = mock.patch.dict(os.environ, {"HIPERCAM_ENV": self.tmp.name})
        patch.start()
        self.addCleanup(patch.stop)

    def test_window_geometry(self):
        from hipercam.plotting.memory import window_geometry

        # positions 0, 0 (the parameters' defaults) are left to the window manager
        self.assertEqual(window_geometry(5, 4, 0, 0), (5, 4, None, None))
        self.assertEqual(window_geometry(5, 4, 0, 10), (5, 4, 0, 10))

    def test_store_geometry(self):
        from hipercam.cline import Cline
        from hipercam.plotting.memory import store_geometry

        names = ["imwidth", "imheight", "imxpos", "imypos"]
        with Cline("HIPERCAM_ENV", ".hipercam", "cmd", []) as cl:
            cl.register("other", Cline.LOCAL, Cline.HIDE)
            cl.set_default("other", "kept")
        self.assertEqual(store_geometry("cmd", [], "im", (5.5, 4, 120, 80)),
                         (5.5, 4, 120, 80))
        self.assertEqual(stored_defaults("cmd", names), [5.5, 4.0, 120, 80])
        # an unknown position keeps the stored one
        self.assertEqual(store_geometry("cmd", [], "im", (6, 3, None, None)),
                         (6, 3, 120, 80))
        self.assertEqual(stored_defaults("cmd", names), [6.0, 3.0, 120, 80])
        # other defaults are kept
        self.assertEqual(stored_defaults("cmd", ["other"]), ["kept"])
        # none stored yet: 0, 0
        self.assertEqual(store_geometry("new", [], "fw", (6, 3, None, None)), (6, 3, 0, 0))

    def test_store_window(self):
        # store_window, for the matplotlib scripts: the Agg backend
        # cannot tell the position, so only the size is stored
        import matplotlib.pyplot as plt
        from hipercam.plotting.mpl import store_window

        fig = plt.figure(figsize=(4, 3))
        try:
            self.assertEqual(store_window(fig, "cmd", [], "fw"), (4.0, 3.0, 0, 0))
        finally:
            plt.close(fig)
        self.assertEqual(stored_defaults("cmd", ["fwwidth", "fwheight"]), [4.0, 3.0])

    def test_remember(self):
        from hipercam.cline import ClineError
        from hipercam.plotting.memory import remember

        class Fig:
            def __init__(self, geometry):
                self._geometry = geometry

            def geometry(self):
                return self._geometry

        with mock.patch("builtins.print"):
            remember({"lc": Fig((7, 5, 10, 20)), "im": Fig(None)}, "cmd", [])
        self.assertEqual(stored_defaults("cmd", ["lcwidth", "lcxpos"]), [7.0, 10])
        # a window that cannot tell its geometry stores nothing
        with self.assertRaises(ClineError):
            stored_defaults("cmd", ["imwidth"])


class TestScaling(unittest.TestCase):
    def setUp(self):
        self.ccd = pdat.make_ccd()

    def test_modes(self):
        self.assertEqual(intensity_limits(self.ccd, "d", (1, 2)), (1, 2))
        self.assertEqual(intensity_limits(self.ccd, "d"), (0.0, 1000.0))
        self.assertEqual(intensity_limits(self.ccd, "p"), intensity_limits(self.ccd, "p", (5, 95)))
        self.assertEqual(intensity_limits(self.ccd, "a"), (self.ccd.min(), self.ccd.max()))
        vmin, vmax = intensity_limits(self.ccd, "p", (5, 95))
        self.assertTrue(vmin < vmax)
        with self.assertRaises(ValueError):
            intensity_limits(self.ccd, "z")

    def test_swapped_region(self):
        a = intensity_limits(self.ccd, "p", (5, 95), (10, 200, 10, 150))
        b = intensity_limits(self.ccd, "p", (5, 95), (200, 10, 150, 10))
        self.assertEqual(a, b)
        self.assertNotEqual(a, intensity_limits(self.ccd, "p", (5, 95)))

    def test_ccd_image(self):
        img = ccd_image(self.ccd)
        self.assertEqual([w.label for w in img.windows], ["E1", "F1"])
        self.assertEqual(img.windows[1].extent, (280.5, 480.5, 200.5, 360.5))
        self.assertIs(img.windows[0].data, self.ccd["E1"].data)
        copy = ccd_image(self.ccd, copy=True)
        self.assertIsNot(copy.windows[0].data, self.ccd["E1"].data)
        self.assertEqual(img.signature(), copy.signature())

    def test_ccd_levels(self):
        vmin, vmax = intensity_limits(self.ccd, "p", (5, 95))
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

    def test_plot_frame_limits(self):
        # the matplotlib frame passes its (iset, ilim, region) on to
        # intensity_limits
        import matplotlib.pyplot as plt
        from hipercam.plotting import mpl

        mccd = pdat.make_mccd()
        ccd = mccd["1"]
        region = (10, 200, 10, 150)
        for iset, ilim, region, expect in [
            ("d", (1.0, 2.0), None, (1.0, 2.0)),
            ("d", None, None, (0.0, 1000.0)),
            ("p", (5.0, 95.0), region, intensity_limits(ccd, "p", (5, 95), region)),
            ("p", None, None, intensity_limits(ccd, "p", (5, 95))),
            ("a", None, None, (ccd.min(), ccd.max())),
        ]:
            fig, axs = mpl.plot_frame(mccd, "1", iset=iset, ilim=ilim, region=region)
            self.assertEqual(axs["1"].images[0].get_clim(), expect)
            plt.close(fig)


class TestSeriesData(unittest.TestCase):
    def test_append_trim(self):
        d = SeriesData(capacity=2)
        d.append(np.arange(5.0), np.arange(5.0) * 2, 0.1, Symbol.FILLED_CIRCLE)
        d.append([5.0, 6.0], [10.0, 12.0], [0.1, 0.2], [Symbol.CROSS, Symbol.CROSS])
        self.assertEqual(len(d), 7)
        self.assertTrue(d.monotonic)
        self.assertEqual(list(d.symb[-2:]), [Symbol.CROSS, Symbol.CROSS])
        d.trim(2.5)
        self.assertEqual(list(d.t), [3.0, 4.0, 5.0, 6.0])
        self.assertEqual(list(d.f), [6.0, 8.0, 10.0, 12.0])
        self.assertEqual(d.visible_slice(4.0, 4.5), slice(0, 3))
        self.assertEqual(d.ntrimmed, 3)
        d.set([1.0], [1.0], 0, Symbol.FILLED_CIRCLE)
        self.assertEqual(d.ntrimmed, 0)

    def test_non_monotonic(self):
        d = SeriesData()
        d.append([1.0, 3.0, 2.0], [1, 2, 3], 0, Symbol.FILLED_CIRCLE)
        self.assertFalse(d.monotonic)
        self.assertEqual(d.visible_slice(0, 1), slice(0, 3))
        d.trim(2.0)
        self.assertEqual(list(d.t), [3.0, 2.0])
        d.set([1.0, 2.0], [1, 2], 0, Symbol.FILLED_CIRCLE)
        self.assertTrue(d.monotonic)


class TestNullBackend(unittest.TestCase):
    def test_everything(self):
        fig = plotting.open_figure("test", backend="null")
        panels = fig.image_panels(["1", "2"], 2, (0, 10, 0, 10))
        panels[0].show_ccd(pdat.make_ccd(), 0, 1)
        panels[0].apertures(pdat.make_ccdaper())
        panels[1].defects(pdat.make_ccddefect())
        self.assertEqual(panels[0].cursor(1, 2), (1, 2, "q"))
        (xy,) = fig.xy_panels([PanelSpec("Y", 0, 1, 0, 1)], "X")
        s = xy.series("red", "green")
        s.append([1.0], [2.0], [0.1], [Symbol.FILLED_CIRCLE])
        xy.set_limits(y2=4)
        fig.refresh()
        fig.idle(0)
        fig.close()


class TestReductionPlotter(unittest.TestCase):
    """Light curve axis logic, independent of any plot backend."""

    def run_plotter(self, tkeep, nframes=400, ngroup=1, **kwargs):
        from hipercam.scripts.reduce import ReductionPlotter

        rf = pdat.make_rfile(**kwargs)
        plotter = ReductionPlotter(
            rf, ["1", "2"], 2, None, implot=False, lcplot=True, psfplot=False, tkeep=tkeep,
            backend="null",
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

    def test_geometries(self):
        red = importlib.import_module("hipercam.scripts.reduce")

        opened = []
        real = plotting.open_figure

        def record(title, geometry=None, plotfile=None, backend=None, **kwargs):
            opened.append((title, geometry))
            return real(title, geometry, plotfile, backend, **kwargs)

        with mock.patch.object(red.plotting, "open_figure", record):
            red.ReductionPlotter(
                pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5), backend="null",
                geometries={"lc": (8, 6, 10, 20), "im": (10, 5, None, None)},
            )
        self.assertEqual(
            sorted(opened),
            [("reduce: images", (10, 5, None, None)),
             ("reduce: light curves", (8, 6, 10, 20))],
        )

    def test_closed_windows(self):
        # closed windows are no longer drawn in; a closed image window stops
        # reduce
        from hipercam.plotting.backends.null import NullFigure
        from hipercam.scripts.reduce import ReductionPlotter

        plotter = ReductionPlotter(
            pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5), backend="null"
        )
        self.assertFalse(plotter.images_closed)
        with mock.patch.object(NullFigure, "is_open", new_callable=mock.PropertyMock,
                               return_value=False), \
             mock.patch.object(plotter, "_plot_images") as images, \
             mock.patch.object(plotter, "_plot_lightcurves") as lightcurves:
            self.assertTrue(plotter.images_closed)
            plotter.update([], None)
        images.assert_not_called()
        lightcurves.assert_not_called()

    def test_plotall(self):
        # blank frames (nskip > 0) are only shown with plotall, and never
        # with apertures
        from hipercam.scripts.reduce import ReductionPlotter

        for plotall in (False, True):
            plotter = ReductionPlotter(
                pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5),
                lcplot=False, backend="null", plotall=plotall,
            )
            plotter.impanels = [mock.Mock(**{"plot_ccd.return_value": (0.0, 1.0)})
                                for _ in range(2)]
            pccd = pdat.make_mccd()
            for ccd in pccd.values():
                ccd.head["DSTATUS"] = False
            with mock.patch("builtins.print"):
                plotter._plot_images(None, pccd)
            for panel in plotter.impanels:
                self.assertEqual(panel.plot_ccd.called, plotall)
                panel.apertures.assert_not_called()

    def test_image_scaling(self):
        # the images get iset, ilim and region as given, and msub works on a
        # copy, leaving the frame for the PSF residuals as it was
        from hipercam.scripts.reduce import ReductionPlotter

        region = (0.5, 512.5, 0.5, 384.5)
        plotter = ReductionPlotter(
            pdat.make_rfile(), ["1", "2"], 2, region, lcplot=False, backend="null",
            msub=True, iset="d", ilim=(10.0, 20.0),
        )
        plotter.impanels = [mock.Mock(**{"plot_ccd.return_value": (0.0, 1.0)})
                            for _ in range(2)]
        pccd = pdat.make_mccd()
        before = pccd.copy()
        with mock.patch("builtins.print"), \
             mock.patch.object(plotter, "_apertures", return_value=None):
            plotter._plot_images([], pccd)
        for panel, cnam in zip(plotter.impanels, ["1", "2"]):
            ccd, iset, ilim, reg = panel.plot_ccd.call_args.args
            self.assertEqual((iset, ilim, reg), ("d", (10.0, 20.0), region))
            self.assertAlmostEqual(ccd["E1"].median(), 0.0)
            np.testing.assert_array_equal(pccd[cnam]["E1"].data, before[cnam]["E1"].data)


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
    "source=hf", "imwidth=0", "imheight=0", "flist=frames.lis", "trim=no", "ccd=0",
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

        pfit = Pfit("1", "E", 100.0, 100.0, 11.0, 6.0, 5.0)
        results, message = pfit.fit(ccd, "m", 6.0, 21.0, 50.0, 1.5, -1.0, 1.0, 4.0)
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

    def test_plot_profile_fit(self):
        # Pfit has no drawing code; matplotlib draws it with plot_profile_fit
        import matplotlib.pyplot as plt
        from hipercam.fitting import Pfit
        from hipercam.plotting import mpl

        self.assertFalse(hasattr(Pfit, "plot"))
        pfit = Pfit("1", "E", 100.0, 120.0, 11.0, 6.0, 5.0)
        fig, ax = plt.subplots()
        dot, circ, sbox = mpl.plot_profile_fit(ax, pfit)
        self.assertEqual(tuple(dot.get_xydata()[0]), (100.0, 120.0))
        self.assertEqual((circ.center, circ.radius), ((100.0, 120.0), 6.0))
        self.assertEqual(list(sbox.get_xdata()), [89.0, 111.0, 111.0, 89.0, 89.0])
        plt.close(fig)


class TestScripts(unittest.TestCase):
    """Runs scripts that plot with the null backend."""

    def setUp(self):
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)
        self.env = mock.patch.dict(
            os.environ, {"HIPERCAM_ENV": self.tmp.name, "HIPERCAM_PLOT_BACKEND": "null"}
        )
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
        rtplot(["rtplot", "defect=syn", "profit=no"] + RTPLOT_ARGS)

    def test_rtplot_stops_when_closed(self):
        # closing the image window stops rtplot after the frame on display
        from hipercam.plotting.backends.null import NullFigure
        from hipercam.scripts.rtplot import rtplot

        write_frames()
        with mock.patch.object(NullFigure, "is_open", new_callable=mock.PropertyMock,
                               side_effect=[True, False]) as is_open, \
             mock.patch("builtins.print") as printed:
            rtplot(["rtplot", "defect=none", "profit=no"] + RTPLOT_ARGS)
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        self.assertIn("rtplot stopped: image window closed", out)
        self.assertEqual(is_open.call_count, 2)

    def test_nrtplot_alias(self):
        # nrtplot runs rtplot, dropping the parameter rtplot does not have
        nrt = importlib.import_module("hipercam.scripts.nrtplot")

        write_frames()
        with mock.patch.object(nrt, "rtplot") as rtplot:
            with self.assertWarns(FutureWarning):
                nrt.nrtplot(["nrtplot", "hf", "imwidth=5", "imheight=4", "tupdate=0.2",
                             "imxpos=10", "memory=yes", "nxf=3", "cmap=hot"])
        rtplot.assert_called_once_with(
            ["rtplot", "hf", "imwidth=5", "imheight=4", "tupdate=0.2", "imxpos=10",
             "memory=yes", "cmap=hot"]
        )
        with self.assertWarns(FutureWarning):
            nrt.nrtplot(["nrtplot", "defect=none", "profit=no", "tupdate=0.2", "memory=no"]
                        + RTPLOT_ARGS)

    @unittest.skipUnless(HAVE_PYQTGRAPH, "needs pyqtgraph")
    def test_hplotserver_no_server(self):
        # each action with no plot server running; the action goes back to
        # 'status' each time, which gives the log's location regardless
        from hipercam.plotting.qt import client
        from hipercam.scripts.hplotserver import hplotserver

        def run(*args):
            with mock.patch("builtins.print") as printed:
                hplotserver(["hplotserver", *args])
            return [" ".join(map(str, c.args)) for c in printed.call_args_list]

        sockdir = tempfile.mkdtemp(dir="/tmp" if os.path.isdir("/tmp") else None)
        try:
            with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_DIR": sockdir}):
                logfile = client.server_files()[3]
                self.assertEqual(run("stop"), ["no plot server running"])
                for args in (["\\"], ["status"]):
                    self.assertEqual(run(*args), ["no plot server running", f"log: {logfile}"])
                self.assertEqual(run("log", "5"), [f"no plot server log ({logfile})"])

                # nlines from the end, or 0 for all of them
                with open(logfile, "w") as fout:
                    fout.writelines(f"line {n}\n" for n in range(30))
                out = run("log", "5")
                self.assertEqual(out[1], "last 5 of 30 lines:\n")
                self.assertEqual(out[2], "".join(f"line {n}\n" for n in range(25, 30)))
                self.assertEqual(run("log", "0")[1], "all 30 lines:\n")
                self.assertEqual(run("log", "40")[1], "all 30 lines:\n")
        finally:
            import shutil

            shutil.rmtree(sockdir, ignore_errors=True)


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

    def test_colour_indices(self):
        # hipercam's named colours fill the colour table in order (white 0,
        # black 1: PGPLOT's background and foreground); other colours get
        # the next index, set up once
        import hipercam.plotting.backends.pgplot_ as pgb

        calls = []
        fake = mock.MagicMock()
        fake.pgscr.side_effect = lambda ci, r, g, b: calls.append((ci, (r, g, b)))
        with mock.patch.object(pgb, "pg", fake):
            fig = pgb.PgplotFigure("/null", False, 0, 0)
            self.assertEqual(calls, list(enumerate(COLOURS.values())))
            self.assertEqual((fig._ci("black"), fig._ci("red")), (1, 2))
            self.assertEqual(fig._ci(COLOURS["red"]), 2)
            self.assertEqual(fig._ci("tab:blue"), len(COLOURS))
            self.assertEqual(fig._ci("tab:blue"), len(COLOURS))
            self.assertEqual(calls[-1], (len(COLOURS), rgb("tab:blue")))
            self.assertEqual(len(calls), len(COLOURS) + 1)

    def test_sizes(self):
        # sizes in points become PGPLOT character heights and line widths
        import hipercam.plotting.backends.pgplot_ as pgb

        self.assertEqual(pgb._ch(10), 1.0)
        self.assertEqual(pgb._mch(5), 1.0)
        # the apertures' width is PGPLOT's 5, as it always was
        self.assertEqual(pgb._lw(Params["aper.lw"]), 5)
        self.assertEqual(pgb._lw(0.1), 1)

        fake = mock.MagicMock()
        with mock.patch.object(pgb, "pg", fake):
            fig = pgb.PgplotFigure("/null", False, 0, 0)
            fig._draw([
                primitives.Text(1, 2, "a", fs=12, bold=True),
                primitives.Markers([1], [2], Symbol.CROSS, ms=7.5),
                primitives.Circle(1, 2, 3, lw=1.8),
            ])
        self.assertEqual([c.args for c in fake.pgsch.call_args_list], [(1.2,), (1.5,)])
        self.assertEqual(
            [c.args for c in fake.pgslw.call_args_list][:3], [(pgb.BOLD_LW,), (1,), (5,)]
        )

    def test_symbols_and_line_styles(self):
        # every symbol and line style has a PGPLOT number, used when drawing
        import hipercam.plotting.backends.pgplot_ as pgb

        self.assertEqual(set(pgb.PG_SYMBOLS), set(Symbol))
        self.assertEqual(set(pgb.PG_LINE_STYLES), set(LineStyle))
        fake = mock.MagicMock()
        fake.pgqvp.return_value = (0.1, 0.9, 0.1, 0.9)
        with mock.patch.object(pgb, "pg", fake):
            fig = pgb.PgplotFigure("/null", False, 0, 0)
            fig._draw([
                primitives.Markers([1], [2], Symbol.OPEN_TRIANGLE),
                primitives.Circle(1, 2, 3, ls=LineStyle.DOT_DASH),
            ])
            (panel,) = fig.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)])
            series = panel.series("red")
            series.append([1.0, 2.0], [1.0, 2.0], 0.1, [Symbol.FILLED_CIRCLE, Symbol.CROSS])
            fake.pgpt.reset_mock()
            series._draw(0)
        self.assertEqual(sorted(c.args[2] for c in fake.pgpt.call_args_list), [5, 17])
        self.assertIn(mock.call(3), fake.pgsls.call_args_list)

    def test_figure_cursor_maps_panels(self):
        # pgcurs reports positions in the frame of the starting panel; the
        # figure's cursor maps them to the panel the cursor is over
        from hipercam.plotting.backends import pgplot_

        fig = plotting.open_figure("test", (8, 4), "c.png", backend="pgplot")
        fig.image_panels(["1", "2", "3"], 2, (0.5, 100.5, 0.5, 50.5))
        vx1, vx2, vy1, vy2 = pgplot_.pg.pgqvp(0)
        sx = 100.0 / (vx2 - vx1)  # data units per panel width
        sy = 50.0 / (vy2 - vy1)

        def at(x, y):
            return mock.patch.object(pgplot_.pg, "pgcurs", return_value=(x, y, "a"))

        with at(20.0, 30.0):
            self.assertEqual(fig.cursor(1.0, 1.0, 0), (0, 20.0, 30.0, "a"))
        # one panel to the right of panel 0 -> panel 1
        with at(20.0 + sx, 30.0):
            pid, x, y, key = fig.cursor(1.0, 1.0, 0)
        self.assertEqual(pid, 1)
        self.assertAlmostEqual(x, 20.0, 3)
        self.assertAlmostEqual(y, 30.0, 3)
        # one panel down from panel 1 -> panel 3, which does not exist: no change
        with at(20.0, 30.0 - sy):
            self.assertEqual(fig.cursor(1.0, 1.0, 1)[0], 1)
        # down and left from panel 1 -> panel 2
        with at(20.0 - sx, 30.0 - sy):
            pid, x, y, key = fig.cursor(1.0, 1.0, 1)
        self.assertEqual(pid, 2)
        self.assertAlmostEqual(x, 20.0, 3)
        self.assertAlmostEqual(y, 30.0, 3)
        with self.assertWarns(UserWarning):
            plotting.open_figure("test", plotfile="d.png", backend="pgplot").image_panels(
                ["1"], 1, (0.5, 100.5, 0.5, 50.5), cmap="hot"
            )

    def test_xy_replot(self):
        fig = plotting.open_figure("test", (8, 6), "lc.png", backend="pgplot")
        top, bottom = fig.xy_panels(
            [PanelSpec("Flux", 0, 10, 0, 1, 1.0), PanelSpec("X", 0, 10, -1, 1, 0.5)],
            "Time",
        )
        s = top.series("red", "green")
        s.append(np.arange(5.0), np.linspace(0.1, 0.9, 5), 0.05, Symbol.FILLED_CIRCLE)
        fig.refresh()
        self.assertEqual(s._ndrawn, 5)
        self.assertFalse(fig._dirty)
        top.set_limits(y2=2.0)
        self.assertTrue(fig._dirty)
        s.append([5.0], [1.5], [0.1], [5])
        fig.refresh()
        self.assertFalse(fig._dirty)
        self.assertEqual(s._ndrawn, 6)
        s.trim(2.0)
        self.assertEqual(s._ndrawn, 4)
        fig.close()
        self.assertTrue(os.path.getsize("lc.png") > 1000)


class TestOutbox(unittest.TestCase):
    def test_coalescing(self):
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        box.put(("open", "t", "1", "", 0, 0, False))
        box.put(("frame", "t", 0, "img1", 1, 2, True, ["a"]))
        box.put(("append", "t", 0, [1], [1], [0], [Symbol.FILLED_CIRCLE]))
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
        fig = plotting.open_figure("test", (8, 4), "im.png", backend="pyqtgraph")
        p1, p2 = fig.image_panels(["CCD 1", "CCD 2"], 2, (0.5, 512.5, 0.5, 384.5))
        mccd = pdat.make_mccd()
        p1.plot_ccd(mccd["1"], "p", (5, 99))
        p1.apertures(pdat.make_ccdaper())
        p2.plot_ccd(mccd["2"], "p", (5, 99))
        p2.defects(pdat.make_ccddefect())
        fig.close()
        img = self._load("im.png")
        self.assertEqual(img.shape[:2], (340, 680))
        # plenty of non-white (image) pixels
        self.assertGreater(np.mean(img[:, :, :3].sum(axis=2) < 2.9), 0.1)

    def test_svg(self):
        fig = plotting.open_figure("test", (6, 4), "lc.svg")
        (panel,) = fig.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
        panel.series("red", "green").append(
            np.arange(10.0), np.linspace(0, 1, 10), 0.05, Symbol.FILLED_CIRCLE
        )
        fig.close()
        with open("lc.svg") as fin:
            self.assertIn("<svg", fin.read(1000))

    def test_reduction(self):
        from hipercam.scripts.reduce import ReductionPlotter

        rf = pdat.make_rfile()
        plotter = ReductionPlotter(rf, ["1", "2"], 2, None, implot=False, lcplot=True,
                                   psfplot=False, tkeep=5.0, backend="pyqtgraph",
                                   plotfiles={"lc": "lc.png"})
        for results in pdat.make_results(300, 2):
            plotter.update(results)
        win = plotter.lcfig.transport.dispatcher.owners[plotter.lcfig.token]
        top = win.xy_panels[0].plot.getViewBox()
        plotter.close()
        (x1, x2), (y1, y2) = top.viewRange()
        self.assertEqual((x1, x2), (5.0, 10.0))
        self.assertTrue(top.state["yInverted"])
        self.assertTrue(os.path.getsize("lc.png") > 10000)

    def test_cursor(self):
        from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 9", backend="pyqtgraph")
        (panel,) = fig.image_panels(["CCD 1"], 1, (0.5, 512.5, 0.5, 384.5))
        panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
        fig.refresh()
        win = fig.transport.dispatcher.windows["test 9"]

        def press():
            event = QtGui.QKeyEvent(
                QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_A,
                QtCore.Qt.KeyboardModifier.NoModifier, "a",
            )
            QtWidgets.QApplication.postEvent(win, event)

        QtCore.QTimer.singleShot(50, press)
        self.assertEqual(panel.cursor(100.0, 200.0), (100.0, 200.0, "a"))
        self.assertIsNone(win.active_cursor)
        fig.close()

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

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 7", (8, 4), backend="pyqtgraph")
        fig.image_panels(["CCD 1", "CCD 2"], 2, (0.5, 512.5, 0.5, 384.5))
        fig.refresh()
        QtWidgets.QApplication.processEvents()
        win = fig.transport.dispatcher.windows["test 7"]
        vb1, vb2 = (panel.plot.getViewBox() for panel in win.image_panels)

        self._drag(vb1, (100, 100), (200, 180), shift=True)
        (x1, x2), (y1, y2) = vb1.viewRange()
        # the rectangle is shown, one axis widened to keep the scales equal
        self.assertTrue(x1 <= 100.5 and x2 >= 199.5 and y1 <= 100.5 and y2 >= 179.5)
        self.assertLess(x2 - x1, 250)
        self.assertLess(y2 - y1, 200)
        # (linked by value, so the last digit may differ)
        np.testing.assert_allclose(vb2.viewRange(), vb1.viewRange(), rtol=1e-12)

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
        fig.close()

    def test_rect_zoom_xy(self):
        # Shift+drag zooms an XY panel to a rectangle, the other panels of
        # the stack following in X; a double-click restores the limits
        from pyqtgraph.Qt import QtWidgets

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 6", (6, 6), backend="pyqtgraph")
        fig.xy_panels(
            [PanelSpec("Flux", 0, 10, 0, 1), PanelSpec("FWHM", 0, 10, 0, 5)], "Time"
        )
        fig.refresh()
        QtWidgets.QApplication.processEvents()
        win = fig.transport.dispatcher.windows["test 6"]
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
        fig.close()

    def test_close_shortcut(self):
        # Ctrl+W (Cmd+W on macOS) closes, i.e. hides, a window
        from pyqtgraph.Qt import QtCore, QtTest, QtWidgets

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 8", backend="pyqtgraph")
        fig.image_panels(["CCD 1"], 1, (0.5, 512.5, 0.5, 384.5))
        fig.refresh()
        win = fig.transport.dispatcher.windows["test 8"]
        win.activateWindow()
        QtWidgets.QApplication.processEvents()
        self.assertTrue(win.isVisible())
        QtTest.QTest.keyClick(
            win, QtCore.Qt.Key.Key_W, QtCore.Qt.KeyboardModifier.ControlModifier
        )
        QtWidgets.QApplication.processEvents()
        self.assertTrue(win.closed)
        self.assertFalse(win.isVisible())
        fig.close()

    def _key(self, win, char):
        from pyqtgraph.Qt import QtCore, QtGui

        win.keyPressEvent(
            QtGui.QKeyEvent(
                QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_Space,
                QtCore.Qt.KeyboardModifier.NoModifier, char,
            )
        )

    def test_figure_cursor_and_events(self):
        # the figure's cursor reports the panel the mouse is over; key presses
        # with no cursor active are queued for Figure.events
        from pyqtgraph.Qt import QtCore, QtWidgets

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 4", backend="pyqtgraph")
        panels = fig.image_panels(["1", "2"], 2, (0.5, 512.5, 0.5, 384.5))
        for panel, ccd in zip(panels, pdat.make_mccd().values()):
            panel.plot_ccd(ccd, "p", (5, 99))
        fig.transport.sync()
        win = fig.transport.dispatcher.windows["test 4"]
        self.assertTrue(fig.live_events)
        vb = win.image_panels[1].plot.getViewBox()
        # let the panels' layout settle before mapping the position
        fig.refresh()
        QtWidgets.QApplication.processEvents()
        target = vb.mapViewToScene(QtCore.QPointF(200.0, 100.0))

        def act():
            win._mouse_moved(target)
            self._key(win, "x")

        QtCore.QTimer.singleShot(50, act)
        pid, x, y, key = fig.cursor(10.0, 10.0, 0)
        self.assertEqual((pid, key), (1, "x"))
        self.assertAlmostEqual(x, 200.0, places=6)
        self.assertAlmostEqual(y, 100.0, places=6)

        # no cursor active: the key is queued, and collected once
        self.assertEqual(fig.events(), [])
        self._key(win, " ")
        events = fig.events()
        self.assertEqual(len(events), 1)
        self.assertEqual((events[0][0], events[0][3]), (1, " "))
        self.assertAlmostEqual(events[0][1], 200.0, places=6)
        self.assertEqual(fig.events(), [])
        fig.close()

    def test_mouse_buttons(self):
        # mouse buttons end a cursor as 'left', 'middle' or 'right'
        from pyqtgraph.Qt import QtCore

        Qt = QtCore.Qt

        class Click:
            def __init__(self, pos, button):
                self.pos, self.btn = pos, button

            def scenePos(self):
                return self.pos

            def button(self):
                return self.btn

            def double(self):
                return False

            def accept(self):
                pass

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 4", backend="pyqtgraph")
        (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
        panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
        fig.transport.sync()
        win = fig.transport.dispatcher.windows["test 4"]
        vb = win.image_panels[0].plot.getViewBox()
        target = vb.mapViewToScene(QtCore.QPointF(200.0, 100.0))
        for button, name in ((Qt.MouseButton.LeftButton, "left"),
                             (Qt.MouseButton.MiddleButton, "middle"),
                             (Qt.MouseButton.RightButton, "right")):
            QtCore.QTimer.singleShot(
                50, lambda b=button: win._mouse_clicked(Click(target, b))
            )
            self.assertEqual(fig.cursor(10.0, 10.0, 0)[3], name)
        fig.close()

    def test_window_closed(self):
        # closing a window tells its figure, which then reports it closed;
        # a cursor in it ends at once with 'q'
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 4", backend="pyqtgraph")
        (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
        fig.transport.sync()
        self.assertTrue(fig.is_open)
        fig.transport.dispatcher.windows["test 4"].close()
        self.assertFalse(fig.is_open)
        self.assertEqual(fig.cursor(1.0, 2.0, 0), (0, 1.0, 2.0, "q"))
        fig.close()
        # the next figure with that title gets a new, open window
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 4", backend="pyqtgraph")
        fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
        fig.transport.sync()
        self.assertTrue(fig.is_open)
        fig.close()

    def test_notices_reach_figures(self):
        # the socket transport's reader passes the server's unprompted
        # messages to the figure they are for, and replies to the caller
        import pickle
        import queue

        from hipercam.plotting.qt.client import SocketTransport

        messages = [("view", "t1", 0, 2.0, 3.0), ("closed", "t1"), ("closed", "t2"),
                    ("sync",)]

        class Conn:
            def recv_bytes(self):
                if not messages:
                    raise EOFError
                return pickle.dumps(messages.pop(0))

        got = []
        transport = SocketTransport.__new__(SocketTransport)
        transport.conn, transport.alive = Conn(), False
        transport._replies, transport._listeners = queue.Queue(), {}
        transport.add_listener("t1", lambda *args: got.append(args))
        transport._read_loop()
        self.assertEqual(got, [("view", 0, 2.0, 3.0), ("closed",)])
        self.assertEqual(transport._replies.get_nowait(), ("sync",))

    def test_colour_map(self):
        from hipercam.plotting import cmaps
        from hipercam.plotting.qt.fastitems import FastImageItem

        self.assertIs(cmaps.lut("Greys"), cmaps.GREY)
        self.assertIs(cmaps.lut(None), cmaps.GREY)
        with self.assertRaises(ValueError):
            cmaps.lut("no-such-map")
        hot = cmaps.lut("hot")
        self.assertEqual(hot.shape, (256, 3))
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 7", backend="pyqtgraph")
        (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5), cmap="hot")
        panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
        fig.transport.sync()
        view = fig.transport.dispatcher.windows["test 7"].image_panels[0]
        item = [i for i in view.images if isinstance(i, FastImageItem)][0]
        self.assertTrue(np.array_equal(item.lut, cmaps.to_argb32(hot)))
        fig.close()

    def test_rtplot_profile_fits(self):
        # targets in two CCDs, a one-off fit with the space bar, the radial
        # profile and FWHM history plots
        from hipercam.plotting.qt import client
        from hipercam.scripts.rtplot import rtplot

        write_frames(4)
        clicks = iter([(0, 81.0, 61.0, "a"), (1, 340.0, 260.0, " "), (0, 400.0, 300.0, "a"),
                       (0, 0.0, 0.0, "q")])
        calls = []
        real_events = client.QtFigure.events

        def events(fig):
            calls.append(real_events(fig))
            return [(1, 79.0, 59.0, " ")] if len(calls) == 2 else []

        env = {"HIPERCAM_ENV": self.tmp.name}
        with mock.patch.dict(os.environ, env), mock.patch(INPROCESS, True), \
             mock.patch.object(client.QtFigure, "cursor", lambda *args: next(clicks)), \
             mock.patch.object(client.QtFigure, "events", events), \
             mock.patch("builtins.print") as printed:
            rtplot(["rtplot", "defect=none", "cmap=viridis", "profit=yes", "fwnmax=2",
                    "fwymax=2", "fwhm=5"] + RTPLOT_ARGS)
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        self.assertIn("2 targets selected", out)
        self.assertIn("no target added", out)  # the miss
        self.assertIn("one-off profile fit", out)
        # the targets are in different CCDs, so no angle
        self.assertNotIn("From target 1 to 2", out)
        self.assertEqual(calls[0], [])  # the real message path works
        windows = client._inprocess[False].dispatcher.windows
        FITS, FWHMS = "rtplot: profile fits", "rtplot: FWHM history"
        self.assertEqual(len(windows[FITS].xy_panels), 2)  # one per target
        (fwhm,) = windows[FWHMS].xy_panels
        self.assertEqual([len(s.data) for s in fwhm.series], [4, 4])
        self.assertAlmostEqual(fwhm.series[0].data.f[-1], 3.9, 1)
        # scrolled along by one frame; Y extended to show FWHMs > fwymax
        (x1, x2), (y1, y2) = fwhm.plot.getViewBox().viewRange()
        self.assertEqual((x1, x2), (1.0, 5.0))
        self.assertGreater(y2, 4.87)
        # new windows take the shapes suited to the plots
        from hipercam.scripts.rtplot import FIT_SIZE, FWHM_SIZE

        for name, (w, h) in ((FITS, FIT_SIZE), (FWHMS, FWHM_SIZE)):
            self.assertAlmostEqual(windows[name].width() / windows[name].height(), w / h, 2)

    def test_rtplot_angle(self):
        # two targets in the same CCD: the angle between them is reported
        from hipercam.scripts.rtplot import rtplot

        write_frames(2)
        clicks = iter([(0, 81.0, 61.0, "a"), (0, 340.0, 260.0, "a"), (0, 0.0, 0.0, "q")])
        env = {"HIPERCAM_ENV": self.tmp.name}
        from hipercam.plotting.qt import client

        with mock.patch.dict(os.environ, env), mock.patch(INPROCESS, True), \
             mock.patch.object(client.QtFigure, "cursor", lambda *args: next(clicks)), \
             mock.patch("builtins.print") as printed:
            rtplot(["rtplot", "defect=none", "profit=yes", "fwnmax=10", "fwhm=5"]
                   + RTPLOT_ARGS)
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        self.assertIn("From target 1 to 2", out)

    def test_rtplot_closed_while_selecting(self):
        # closing the image window while selecting targets finishes the
        # selection, as 'q' does: rtplot carries on in a new window
        from hipercam.plotting.qt import client
        from hipercam.scripts.rtplot import rtplot

        write_frames(3)
        clicks = iter([(0, 81.0, 61.0, "a"), None])

        def cursor(fig, x, y, panel=0):
            click = next(clicks)
            if click is None:
                fig.transport.dispatcher.windows["rtplot: images"].close()
                return (panel, x, y, "q")
            return click

        env = {"HIPERCAM_ENV": self.tmp.name}
        with mock.patch.dict(os.environ, env), mock.patch(INPROCESS, True), \
             mock.patch.object(client.QtFigure, "cursor", cursor), \
             mock.patch("builtins.print") as printed:
            rtplot(["rtplot", "defect=none", "profit=yes", "fwhm=5"] + RTPLOT_ARGS)
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        self.assertIn("Target 1 selected", out)
        self.assertIn("target selection finished", out)
        self.assertIn("1 targets selected", out)
        self.assertEqual(out.count("targ 1:"), 3)  # fitted in every frame
        self.assertNotIn("stopped", out)
        self.assertEqual(out.count("ccd 1:"), 3)  # every frame shown
        win = client._inprocess[False].dispatcher.windows["rtplot: images"]
        self.assertFalse(win.closed)
        self.assertEqual(len(win.image_panels), 2)

    def test_limits_keep_zoom(self):
        # setting X limits or panning keeps the user's zoom in Y and X
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 14", backend="pyqtgraph", default_size=(6, 3))
        (panel,) = fig.xy_panels([PanelSpec("y", 0, 10, 0, 100)], "x")
        fig.transport.sync()
        win = fig.transport.dispatcher.windows["test 14"]
        self.assertAlmostEqual(win.width() / win.height(), 2.0, 2)
        vb = win.xy_panels[0].plot.getViewBox()
        vb.setRange(xRange=(2, 4), yRange=(20, 30), padding=0)  # user zoom
        panel.set_limits(x1=5, x2=15)
        fig.transport.sync()
        self.assertEqual(vb.viewRange(), [[5.0, 15.0], [20.0, 30.0]])
        vb.setRange(xRange=(6, 8), padding=0)
        panel.pan(3)
        fig.transport.sync()
        self.assertEqual(vb.viewRange()[0], [9.0, 11.0])
        fig.close()
        # an existing window keeps its size
        win.resize(500, 400)
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 14", backend="pyqtgraph", default_size=(6, 3))
        fig.transport.sync()
        self.assertEqual((win.width(), win.height()), (500, 400))
        fig.close()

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
        fig = plotting.open_figure("test", (4, 4), "o.png", backend="pyqtgraph")
        (panel,) = fig.image_panels([""], 1, (0.5, 100.5, 0.5, 100.5))
        panel.show_ccd(ccd, 0.0, 1.0)
        fig.close()
        img = self._load("o.png")[:, :, :3].sum(axis=2)
        col = img[:, img.shape[1] // 2]
        dark = np.where(col < 0.3)[0]
        light = np.where(col > 2.7)[0]
        self.assertLess(dark.mean(), light.mean())  # dark rows nearer the top

    def test_zoom_resamples(self):
        from hipercam.plotting.qt.fastitems import FastImageItem

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 8", backend="pyqtgraph")
        (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
        panel.show_ccd(pdat.make_fullframe_ccd(), 0.0, 3000.0)
        fig.transport.sync()
        win = fig.transport.dispatcher.windows["test 8"]
        win.resize(400, 300)
        fig.transport.sync()
        view = win.image_panels[0]
        items = [i for i in view.images if isinstance(i, FastImageItem)]
        self.assertTrue(items)
        self.assertGreater(max(items[0].strides), 1)
        view.plot.getViewBox().setRange(xRange=(1, 50), yRange=(1, 40), padding=0)
        fig.transport.sync()
        self.assertEqual(items[0].strides, (1, 1))
        fig.close()

    def test_images_below_overlays(self):
        # the image stays below what is drawn on it when the program sends it
        # sampled differently, as it does after a zoom (new image items, as
        # the sampled image has a new shape)
        from hipercam.plotting.qt.client import sample_image
        from hipercam.plotting.qt.fastitems import FastImageItem

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 11", backend="pyqtgraph")
        (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
        image = ccd_levels(pdat.make_fullframe_ccd(), 0.0, 3000.0)
        panel.show_ccd(pdat.make_fullframe_ccd(), 0.0, 3000.0)
        panel.draw([primitives.Circle(25.0, 20.0, 5.0, "red")])
        fig.transport.sync()
        view = fig.transport.dispatcher.windows["test 11"].image_panels[0]
        old = list(view.images)
        view.resample(sample_image(image, 4.0, 4.0)[0])
        images = [i for i in view.images if isinstance(i, FastImageItem)]
        self.assertTrue(images and images[0] not in old)
        # the scene's items, topmost first
        order = view.plot.scene().items()
        top_image = min(order.index(item) for item in images)
        self.assertTrue(view.overlays)
        for item in view.overlays + view.static:
            item = getattr(item, "item", item)  # FreeText wraps its item
            self.assertLess(order.index(item), top_image)
        fig.close()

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

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 8", backend="pyqtgraph")
        (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
        ccd = pdat.make_fullframe_ccd()
        win = fig.transport.dispatcher.windows["test 8"]
        for size in ((400, 300), (900, 700)):
            win.resize(*size)
            panel.show_ccd(ccd, 0.0, 3000.0)
            fig.transport.sync()
            view = win.image_panels[0]
            items = [i for i in view.images if isinstance(i, FastImageItem)]
            full = [item.buf.copy() for item in items]
            self.assertGreater(max(items[0].strides), 1)
            ux, uy = view.vb.viewPixelSize()
            dpr = win.devicePixelRatioF()
            sampled, steps = sample_image(ccd_levels(ccd, 0.0, 3000.0), ux / dpr, uy / dpr)
            self.assertIsNotNone(steps)
            view.resample(sampled)
            fig.transport.sync()
            items = [i for i in view.images if isinstance(i, FastImageItem)]
            for item, buf in zip(items, full):
                self.assertEqual(item.strides, (1, 1))
                self.assertTrue(np.array_equal(item.buf, buf))
        fig.close()

    def test_context_menu_numpy_limits(self):
        # numpy limits once left numpy bools in the ViewBox state, which PyQt
        # rejected when the right-click menu was raised (no menu appeared)
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 8", backend="pyqtgraph")
        lo, hi = np.float64(0.5), np.float64(100.5)
        fig.image_panels(["CCD"], 1, (lo, hi, hi, lo))
        fig.transport.sync()
        win = fig.transport.dispatcher.windows["test 8"]
        vb = win.image_panels[0].vb
        self.assertIs(type(vb.state["yInverted"]), bool)
        vb.menu.updateState()
        (panel,) = fig.xy_panels([PanelSpec("f", lo, hi, hi, lo)], "t")
        fig.transport.sync()
        vb = win.xy_panels[0].vb
        self.assertIs(type(vb.state["yInverted"]), bool)
        vb.menu.updateState()
        fig.close()

    def test_linked_image_panels(self):
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 6", backend="pyqtgraph")
        panels = fig.image_panels(["1", "2", "3"], 2, (0.5, 512.5, 0.5, 384.5))
        mccd = pdat.make_mccd(nccd=3)
        for panel, ccd in zip(panels, mccd.values()):
            panel.plot_ccd(ccd, "p", (5, 99))
        fig.transport.sync()
        views = [p.plot.getViewBox() for p in fig.transport.dispatcher.windows["test 6"].image_panels]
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
        fig.close()

    def test_window_geometry(self):
        # a new window takes the geometry asked for, and reports it; a window
        # already open keeps its own; a window the user closes reports where
        # it was
        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 12", (5, 4, 120, 80), backend="pyqtgraph")
        fig.transport.sync()
        width, height, xpos, ypos = fig.geometry()
        self.assertAlmostEqual(width, 5, delta=0.02)
        self.assertAlmostEqual(height, 4, delta=0.02)
        self.assertEqual((xpos, ypos), (120, 80))

        with mock.patch(INPROCESS, True):
            fig2 = plotting.open_figure("test 12", (3, 2, 10, 10), backend="pyqtgraph")
        fig2.transport.sync()
        self.assertEqual(fig2.geometry(), (width, height, xpos, ypos))
        # the first figure no longer owns the window
        self.assertIsNone(fig.geometry())

        win = fig2.transport.dispatcher.windows["test 12"]
        win.close()
        self.assertFalse(fig2.is_open)
        self.assertEqual(fig2.geometry(), (width, height, xpos, ypos))
        fig2.close()
        fig.close()

    def test_reduction_memory(self):
        # reduce's plots store their windows' geometries when closed
        red = importlib.import_module("hipercam.scripts.reduce")

        env = {"HIPERCAM_ENV": self.tmp.name}
        with mock.patch.dict(os.environ, env), mock.patch(INPROCESS, True), \
             mock.patch("builtins.print"):
            plotter = red.ReductionPlotter(
                pdat.make_rfile(), ["1", "2"], 2, (0.5, 512.5, 0.5, 384.5),
                backend="pyqtgraph", geometries={"lc": (6, 5, 30, 40)},
                memory=("reduce", []),
            )
            plotter.close()
            width, xpos, ypos = stored_defaults("reduce", ["lcwidth", "lcxpos", "lcypos"])
            self.assertAlmostEqual(width, 6, delta=0.02)
            self.assertEqual((xpos, ypos), (30, 40))
            # the image window too, at its default size
            self.assertGreater(stored_defaults("reduce", ["imwidth"])[0], 0)

    def test_rtplot_memory(self):
        # rtplot opens its window where asked, and stores where it was
        from hipercam.plotting.qt import client
        from hipercam.scripts.rtplot import rtplot

        # a window left open by an earlier test would keep its own geometry
        win = client.inprocess_transport(False).dispatcher.windows.get("rtplot: images")
        if win is not None:
            win.close()
        write_frames()
        env = {"HIPERCAM_ENV": self.tmp.name}
        args = [a for a in RTPLOT_ARGS if not a.startswith(("imwidth", "imheight"))]
        with mock.patch.dict(os.environ, env), mock.patch(INPROCESS, True), \
             mock.patch("builtins.print"):
            rtplot(["rtplot", "defect=none", "profit=no", "imwidth=5", "imheight=4",
                    "imxpos=50", "imypos=60", "memory=yes"] + args)
            self.assertEqual(stored_defaults("rtplot", ["imxpos", "imypos"]), [50, 60])

    def test_symbols_and_line_styles(self):
        # every symbol and line style has a Qt equivalent
        from hipercam.plotting.qt import scene

        self.assertEqual(set(scene._SYMBOLS) | {Symbol.DOT}, set(Symbol))
        self.assertEqual(set(scene._PEN_STYLES), set(LineStyle))
        for symbol in Symbol:
            self.assertIn("symbol", scene.symbol_style(symbol, 5, "red"))

    def test_fixed_sizes(self):
        # text has the style's size in points whatever the number of panels
        import pyqtgraph as pg
        from hipercam.plotting.qt.scene import FreeText

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 10", backend="pyqtgraph")
        for npanel in (1, 4):
            panels = fig.image_panels([str(n) for n in range(npanel)], 2,
                                      (0.5, 512.5, 0.5, 384.5))
            panels[0].plot_ccd(pdat.make_ccd(), "p", (5, 99))
            panels[0].apertures(pdat.make_ccdaper())
            fig.transport.sync()
            view = fig.transport.dispatcher.windows["test 10"].image_panels[0]
            font = view.plot.getAxis("bottom").style["tickFont"]
            self.assertEqual(font.pointSizeF(), Params["axis.number.fs"])
            labels = [lab for lab in view.static if isinstance(lab, FreeText)]
            self.assertEqual(labels[0].item.font().pointSizeF(), Params["win.label.fs"])
            texts = [item for item in view.overlays if isinstance(item, pg.TextItem)]
            self.assertTrue(texts)
            for text in texts:
                font = text.textItem.font()
                self.assertEqual(font.pointSizeF(), Params["aper.label.fs"])
                self.assertTrue(font.bold())
        # XY panels have sizes of their own
        fig.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
        fig.transport.sync()
        view = fig.transport.dispatcher.windows["test 10"].xy_panels[0]
        font = view.plot.getAxis("left").style["tickFont"]
        self.assertEqual(font.pointSizeF(), Params["xy.axis.number.fs"])
        fig.close()

    def test_window_labels_hidden_out_of_view(self):
        from hipercam.plotting.qt.scene import FreeText

        with mock.patch(INPROCESS, True):
            fig = plotting.open_figure("test 5", backend="pyqtgraph")
        (panel,) = fig.image_panels(["1"], 1, (0.5, 512.5, 0.5, 384.5))
        panel.plot_ccd(pdat.make_ccd(), "p", (5, 99))
        fig.transport.sync()
        view = fig.transport.dispatcher.windows["test 5"].image_panels[0]
        labels = {lab.item.text(): lab for lab in view.static if isinstance(lab, FreeText)}
        self.assertEqual(sorted(labels), ["E1", "F1"])
        self.assertTrue(all(lab.item.isVisible() for lab in labels.values()))
        # zoom on window F1 (lower-left corner at 280.5, 200.5): E1's corner
        # (20.5, 10.5) goes out of view
        vb = view.plot.getViewBox()
        vb.setRange(xRange=(250, 480), yRange=(180, 360), padding=0)
        fig.transport.sync()  # the view updates its transform when painting
        self.assertFalse(labels["E1"].item.isVisible())
        self.assertTrue(labels["F1"].item.isVisible())
        view.reset_range()
        fig.transport.sync()
        self.assertTrue(labels["E1"].item.isVisible())
        fig.close()

    def test_server(self):
        import hipercam.plotting.qt.client as client

        sockdir = tempfile.mkdtemp(dir="/tmp" if os.path.isdir("/tmp") else None)
        env = {"HIPERCAM_PLOT_DIR": sockdir, "HIPERCAM_ENV": self.tmp.name}
        with mock.patch.dict(os.environ, env):
            saved, client._socket = client._socket, None
            try:
                fig = plotting.open_figure("test", (6, 4), backend="pyqtgraph")
                (panel,) = fig.image_panels(["CCD 1"], 1, (0.5, 512.5, 0.5, 384.5))
                ccd = pdat.make_ccd()
                for n in range(10):
                    panel.plot_ccd(ccd, "p", (5, 99))
                    panel.apertures(pdat.make_ccdaper())
                    fig.refresh()
                transport = fig.transport
                self.assertEqual(transport.sync(), ("sync",))
                path = os.path.abspath("server.png")
                self.assertEqual(transport.call(("save", fig.token, path)), ("saved", path))
                self.assertTrue(os.path.getsize(path) > 10000)
                # the window's geometry, for window memory
                width, height, xpos, ypos = fig.geometry()
                self.assertAlmostEqual(width, 6, delta=0.02)
                self.assertAlmostEqual(height, 4, delta=0.02)
                self.assertIsInstance(xpos, int)
                fig.close()
                # a second figure re-uses the server and the window
                fig = plotting.open_figure("test", backend="pyqtgraph")
                self.assertIs(fig.transport, transport)
                fig.close()

                # once the server has reported the panel's scale, large
                # images are sent sampled; closing sends the last one in full
                fig = plotting.open_figure("test", (4, 3), backend="pyqtgraph")
                (panel,) = fig.image_panels(["big"], 1, (0.5, 2048.5, 0.5, 1024.5))
                big = pdat.make_fullframe_ccd()
                deadline = time.monotonic() + 10
                while panel._scale == (None, None) and time.monotonic() < deadline:
                    time.sleep(0.05)
                self.assertIsNotNone(panel._scale[0])
                panel.show_ccd(big, 0.0, 3000.0)
                self.assertIsNotNone(panel._steps)
                self.assertTrue(all(max(step) > 1 for step in panel._steps))
                before = transport.call(("stats",))[1]["resamples"]

                # hplotserver reports the server and the window in use
                import hipercam
                from hipercam.scripts.hplotserver import hplotserver

                info = client.server_status()
                self.assertTrue(info["compatible"])
                self.assertEqual(info["version"], hipercam.__version__)
                self.assertIn({"title": "test", "in_use": True}, info["windows"])
                with mock.patch("builtins.print") as printed:
                    hplotserver(["hplotserver", "status"])
                out = [" ".join(map(str, c.args)) for c in printed.call_args_list]
                self.assertIn(f"process {info['pid']}", out[0])
                self.assertIn("  test (a command is plotting in it)", out)
                fig.close()
                self.assertIsNone(panel._steps)
                self.assertEqual(transport.call(("stats",))[1]["resamples"], before + 1)
            finally:
                self.assertTrue(client.stop_server())
                client._socket = saved
                import shutil

                shutil.rmtree(sockdir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
