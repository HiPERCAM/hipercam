"""
Tests of the backend-independent parts of hipercam.plotting, the null
backend and (if pyqtgraph is available) the Qt backend.
"""

import os
import tempfile
import xml.etree.ElementTree as ET
from unittest import mock

import numpy as np
import pytest

import hipercam as hcam
from hipercam import plotting
from hipercam.plotting import PanelSpec, overlays, primitives
from hipercam.plotting.buffers import SeriesData
from hipercam.plotting.layout import grid_position, grid_shape
from hipercam.plotting.scaling import ccd_image, intensity_limits
from hipercam.plotting.style import COLOURS_RGB, LineStyle, Params, Symbol, rgb
from hipercam.tests import plotting_data as pdat

try:
    import pyqtgraph  # noqa: F401

    HAVE_PYQTGRAPH = True
except Exception:
    HAVE_PYQTGRAPH = False


class TestDeviceNames:
    def test_parse(self):
        assert plotting.parse_device("1/xs") == ("1", "xs")
        assert plotting.parse_device("/xs") == ("", "xs")
        assert plotting.parse_device("/NULL") == ("", "null")
        assert plotting.parse_device("a/b/plot.png/png") == ("a/b/plot.png", "png")
        assert plotting.parse_device("xs") == ("", "xs")

    def test_backend_for(self):
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": ""}):
            assert plotting.backend_for("null") == "null"
            assert plotting.backend_for("xs") == plotting.DEFAULT_INTERACTIVE_BACKEND
            assert plotting.backend_for("cps") == "pgplot"
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": "pgplot"}):
            assert plotting.backend_for("xs") == "pgplot"
            # /null is never overridden
            assert plotting.backend_for("null") == "null"

    def test_unknown_backend(self):
        with pytest.raises(ValueError):
            plotting.open_device("/xs", backend="no-such-backend")

    def test_fallback(self):
        from hipercam.plotting.backends.null import NullDevice

        made = []

        def factory(*args):
            made.append(args)
            return NullDevice()

        plotting.register_backend("test-fallback", factory)
        broken = {"pyqtgraph": "no_such_module_for_test:factory"}
        with (
            mock.patch.dict(plotting._BACKENDS, broken),
            mock.patch.object(plotting, "FALLBACK_BACKEND", "test-fallback"),
            mock.patch.dict(os.environ, {"HIPERCAM_PLOT_BACKEND": ""}),
        ):
            with pytest.warns(UserWarning):
                plotting.open_device("1/xs")
            assert len(made) == 1
            # no fallback if the backend was asked for explicitly
            with pytest.raises(ImportError):
                plotting.open_device("1/xs", backend="pyqtgraph")

    def test_register_backend(self):
        calls = []

        def factory(spec, name, kind, width, height, title):
            calls.append((spec, name, kind, width, height, title))
            return plotting.backends.null.NullDevice()

        import hipercam.plotting.backends.null  # noqa: F401

        plotting.register_backend("test-backend", factory)
        dev = plotting.open_device("3/xs", 5, 4, "hello", backend="test-backend")
        assert isinstance(dev, plotting.Device)
        assert calls == [("3/xs", "3", "xs", 5.0, 4.0, "hello")]
        # width without height is ignored
        plotting.open_device("3/xs", 5, 0, backend="test-backend")
        assert calls[-1][3:5] == (0.0, 0.0)


class TestStyleLayout:
    def test_rgb(self):
        assert rgb(2) == COLOURS_RGB[2]
        assert rgb("blue") == COLOURS_RGB[4]
        assert rgb((0.1, 0.2, 0.3)) == (0.1, 0.2, 0.3)

    def test_matplotlib_colours(self):
        from hipercam import mpl

        assert mpl.rgb("red") == rgb("red")
        assert mpl.rgb("blue") == rgb("blue")
        assert mpl.rgb("#ff8000") == (1, 128 / 255, 0)
        with pytest.raises(ValueError):
            mpl.rgb("not-a-colour")
        assert mpl.ctrans("tab:blue") == "tab:blue"
        assert mpl.ctrans("!") is None
        with pytest.warns(UserWarning):
            assert mpl.ctrans("not-a-colour") == "black"

    def test_reduction_colour_names(self):
        from hipercam.reduction import ctrans

        assert ctrans("green") == 3
        assert ctrans("!") is None
        with pytest.warns(UserWarning):
            assert ctrans("unknown") == 1

    def test_grid(self):
        assert grid_shape(5, 2) == (2, 3)
        assert grid_shape(4, 2) == (2, 2)
        assert grid_shape(1, 3) == (3, 1)
        assert [grid_position(i, 2) for i in range(4)] == [
            (0, 0),
            (1, 0),
            (0, 1),
            (1, 1),
        ]


class TestOverlays:
    @pytest.fixture(autouse=True)
    def setup(self):
        self.ca = pdat.make_ccdaper()

    def test_target_aperture(self):
        prims = overlays.aperture(self.ca["1"], "1", self.ca)
        circles = [p for p in prims if isinstance(p, primitives.Circle)]
        # target, 2 sky, 1 mask, 1 extra
        assert len(circles) == 5
        assert circles[0].ci == Params["aper.target.ci"]
        assert circles[1].ci == Params["aper.sky.ci"]
        assert circles[0].lw == Params["aper.lw"]
        dashed = [p for p in prims if getattr(p, "ls", 1) == LineStyle.DASHED]
        assert len(dashed) == 4
        (text,) = [p for p in prims if isinstance(p, primitives.Text)]
        assert (text.x, text.y, text.fjust) == (80.0 - 15.0, 60.0 - 15.0, 1.0)

    def test_reference_aperture(self):
        prims = overlays.aperture(self.ca["2"], "2", self.ca)
        circles = [p for p in prims if isinstance(p, primitives.Circle)]
        assert all(c.ci == Params["aper.reference.ci"] for c in circles)

    def test_link(self):
        prims = overlays.aperture(self.ca["3"], "3", self.ca)
        (arrow,) = [p for p in prims if isinstance(p, primitives.Arrow)]
        a3, a2 = self.ca["3"], self.ca["2"]
        d = np.hypot(a2.x - a3.x, a2.y - a3.y)
        ux, uy = (a2.x - a3.x) / d, (a2.y - a3.y) / d
        assert round(abs(arrow.x1 - (a3.x + a3.rtarg * ux)), 7) == 0
        assert round(abs(arrow.y1 - (a3.y + a3.rtarg * uy)), 7) == 0
        assert round(abs(arrow.x2 - (a2.x - a2.rtarg * ux)), 7) == 0
        assert round(abs(arrow.y2 - (a2.y - a2.rtarg * uy)), 7) == 0
        with pytest.raises(ValueError):
            overlays.aperture(self.ca["3"], "3", None)

    def test_defects(self):
        prims = overlays.ccd_defects(pdat.make_ccddefect())
        markers = [p for p in prims if isinstance(p, primitives.Markers)]
        assert sorted(len(m.x) for m in markers) == [1, 1]
        lines = [p for p in prims if isinstance(p, primitives.Polyline)]
        assert sorted(p.ls for p in lines) == [LineStyle.SOLID, LineStyle.DASHED]
        texts = sorted(p.text for p in prims if isinstance(p, primitives.Text))
        assert texts == ["12", "46"]

    def test_compo_dash_dot(self):
        aper = self.ca["2"].copy()
        aper.compo = True
        circles = [
            p for p in overlays.aperture(aper) if isinstance(p, primitives.Circle)
        ]
        assert all(c.ls == LineStyle.DOT_DASH for c in circles)

    def test_rect(self):
        r = primitives.rect(1, 2, 3, 4, ci=3)
        assert list(r.x) == [1, 2, 2, 1, 1]
        assert list(r.y) == [3, 3, 4, 4, 3]


class TestScaling:
    @pytest.fixture(autouse=True)
    def setup(self):
        self.ccd = pdat.make_ccd()

    def test_modes(self):
        assert intensity_limits(self.ccd, "d", dlo=1, dhi=2) == (1, 2)
        assert intensity_limits(self.ccd, "a") == (self.ccd.min(), self.ccd.max())
        vmin, vmax = intensity_limits(self.ccd, "p", 5, 95)
        assert vmin < vmax
        with pytest.raises(ValueError):
            intensity_limits(self.ccd, "z")

    def test_swapped_region(self):
        a = intensity_limits(self.ccd, "p", 5, 95, 10, 200, 10, 150)
        b = intensity_limits(self.ccd, "p", 5, 95, 200, 10, 150, 10)
        assert a == b

    def test_ccd_image(self):
        img = ccd_image(self.ccd)
        assert [w.label for w in img.windows] == ["E1", "F1"]
        assert img.windows[1].extent == (280.5, 480.5, 200.5, 360.5)
        assert img.windows[0].data is self.ccd["E1"].data
        copy = ccd_image(self.ccd, copy=True)
        assert copy.windows[0].data is not self.ccd["E1"].data
        assert img.signature() == copy.signature()


class TestSeriesData:
    def test_append_trim(self):
        d = SeriesData(capacity=2)
        d.append(np.arange(5.0), np.arange(5.0) * 2, 0.1, Symbol.FILLED_CIRCLE)
        d.append([5.0, 6.0], [10.0, 12.0], [0.1, 0.2], [Symbol.CROSS, Symbol.CROSS])
        assert len(d) == 7
        assert d.monotonic
        assert list(d.symb[-2:]) == [5, 5]
        d.trim(2.5)
        assert list(d.t) == [3.0, 4.0, 5.0, 6.0]
        assert list(d.f) == [6.0, 8.0, 10.0, 12.0]
        assert d.visible_slice(4.0, 4.5) == slice(0, 3)
        assert d.ntrimmed == 3
        d.set([1.0], [1.0], 0, 17)
        assert d.ntrimmed == 0

    def test_non_monotonic(self):
        d = SeriesData()
        d.append([1.0, 3.0, 2.0], [1, 2, 3], 0, 17)
        assert not d.monotonic
        assert d.visible_slice(0, 1) == slice(0, 3)
        d.trim(2.0)
        assert list(d.t) == [3.0, 2.0]
        d.set([1.0, 2.0], [1, 2], 0, 17)
        assert d.monotonic


class TestNullBackend:
    def test_everything(self):
        dev = plotting.open_device("/null")
        panels = dev.image_panels(["1", "2"], 2, 0, 10, 0, 10)
        panels[0].show_ccd(pdat.make_ccd(), 0, 1)
        panels[0].apertures(pdat.make_ccdaper())
        panels[1].defects(pdat.make_ccddefect())
        assert panels[0].cursor(1, 2) == (1, 2, "q")
        (xy,) = dev.xy_panels([PanelSpec("Y", 0, 1, 0, 1)], "X")
        s = xy.series(2, 3)
        s.append([1.0], [2.0], [0.1], [17])
        xy.set_limits(y2=4)
        dev.refresh()
        dev.idle(0)
        dev.close()


class TestReductionPlotter:
    """Light curve axis logic, independent of any plot device."""

    def run_plotter(self, tkeep, nframes=400, ngroup=1, **kwargs):
        from hipercam.reduction import ReductionPlotter

        rf = pdat.make_rfile(**kwargs)
        plotter = ReductionPlotter(
            rf,
            ["1", "2"],
            2,
            None,
            implot=False,
            lplot=True,
            psfplot=False,
            tkeep=tkeep,
        )
        for results in pdat.make_results(nframes, ngroup):
            plotter.update(results)
        return plotter

    def test_time_axis(self):
        # 400 frames at 2 secs = 13.3 minutes; extend_x = 10
        p = self.run_plotter(0.0)
        for lim in p.limits.values():
            assert lim[:2] == [0, 20.0]
        p = self.run_plotter(5.0)
        for lim in p.limits.values():
            assert lim[:2] == [15.0, 20.0]
        # buffers were trimmed to the last 5 minutes (+1 for hysteresis)
        buf = p.buffers["light"][0][0]
        assert buf.t[-1] - buf.t[0] < 6.0

    def test_magnitudes_inverted(self):
        p = self.run_plotter(0.0)
        y1, y2 = p.limits["light"][2:]
        assert y1 > y2
        fs = np.concatenate([np.array(b.f) for b, s in p.buffers["light"]])
        assert y2 <= fs.min() and fs.max() <= y1

    def test_flux(self):
        p = self.run_plotter(
            0.0, linear=True, position=False, transmission=False, seeing=False
        )
        assert list(p.panels) == ["light"]
        y1, y2 = p.limits["light"][2:]
        assert y1 < y2

    def test_everything_sent(self):
        p = self.run_plotter(0.0, ngroup=3)
        for pairs in p.buffers.values():
            for buf, series in pairs:
                assert buf.nsent == len(buf.t)
                assert not getattr(buf, "rescaled", False)
        # transmission drops by 30% after 70% of the run, so its
        # normalisation will have been increased at the start
        assert all(100 * b.f[0] / b.fmax <= 110 for b, s in p.buffers["trans"])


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
    "source=hf",
    "width=0",
    "height=0",
    "flist=frames.lis",
    "trim=no",
    "ccd=0",
    "nx=2",
    "pause=0",
    "plotall=no",
    "bias=none",
    "dark=none",
    "flat=none",
    "fmap=none",
    "setup=no",
    "msub=no",
    "iset=p",
    "plo=5",
    "phi=99.5",
    "xlo=0.5",
    "xhi=512.5",
    "ylo=0.5",
    "yhi=384.5",
]


class TestProfit:
    """Profile fits with the read noise estimated from the data (read < 0)."""

    def _ccd(self, peak, offset=0.0, sky=0.0, read=5.0, beta=2.5, fwhm=6.0):
        from hipercam.ccd import CCD
        from hipercam.group import Group
        from hipercam.window import Window, Winhead

        rng = np.random.default_rng(3)
        Y, X = np.mgrid[1:201, 1:201].astype(float)
        alpha = 4 * (2 ** (1 / beta) - 1) / fwhm**2
        d = sky + peak / (1 + alpha * ((X - 100) ** 2 + (Y - 100) ** 2)) ** beta
        d += rng.normal(0, 1, d.shape) * np.sqrt(read**2 + d) + offset
        winds = Group(Window)
        winds["E"] = Window(Winhead(1, 1, 200, 200, 1, 1, "LL"), d.astype(np.float32))
        return CCD(winds, 200, 200)

    def _fit(self, ccd):
        from hipercam.fitting import Fpar

        fpar = Fpar("1", "E", 100.0, 100.0, 11.0, 6.0, 5.0)
        results, message = fpar.fit(ccd, "m", 6.0, 21.0, 50.0, 1.5, -1.0, 1.0, 4.0)
        assert results is not None
        return message

    def test_bright_star(self):
        # broad wings fill the fit region: the read noise was once not measured
        for peak in (500.0, 30000.0):
            message = self._fit(self._ccd(peak))
            read = float(message.split("read = ")[1].split()[0].rstrip(","))
            assert abs(read - 5.0) < 0.5

    def test_offset(self):
        # data with an un-subtracted bias level: the offset is removed
        message = self._fit(self._ccd(5000.0, offset=2000.0, sky=100.0))
        corr = float(message.split("bias correction of ")[1].rstrip("."))
        assert abs(corr - 2000.0) < 50.0


class TestScripts:
    """Runs scripts that plot with a '/null' device."""

    @pytest.fixture(autouse=True)
    def setup(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        monkeypatch.setenv("HIPERCAM_ENV", str(tmp_path))

    def test_hplot(self):
        from hipercam.scripts.hplot import hplot

        pdat.make_mccd().write("syn.hcm")
        hplot(
            [
                "hplot",
                "syn",
                "plotfile=syn.png",
                "ccd=0",
                "nx=2",
                "msub=yes",
                "iset=p",
                "plo=5",
                "phi=99",
                "xlo=0.5",
                "xhi=512.5",
                "ylo=0.5",
                "yhi=384.5",
            ]
        )
        assert os.path.exists("syn.png")

    def test_rtplot(self):
        from hipercam import defect
        from hipercam.scripts.rtplot import rtplot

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
            with pytest.warns(FutureWarning):
                nrt.nrtplot(
                    [
                        "nrtplot",
                        "hf",
                        "imwidth=5",
                        "imheight=4",
                        "tupdate=0.2",
                        "memory=yes",
                        "cmap=hot",
                    ]
                )
        rtplot.assert_called_once_with(
            ["rtplot", "hf", "width=5", "height=4", "cmap=hot"]
        )
        with pytest.warns(FutureWarning):
            nrt.nrtplot(
                [
                    "nrtplot",
                    "device=/null",
                    "defect=none",
                    "profit=no",
                    "imwidth=0",
                    "imheight=0",
                    "tupdate=0.2",
                ]
                + [a for a in RTPLOT_ARGS if not a.startswith(("width", "height"))]
            )


class TestOutbox:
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
        assert [m[0] for m in msgs] == ["open", "frame", "append", "frame", "limits"]
        # the newer image replaced the older one, keeping later overlays only
        assert msgs[1] == ("frame", "t", 0, "img2", 3, 4, True, ["c", "d"])
        assert msgs[3][3] == "imgX"
        assert msgs[4] == ("limits", "t", 0, 0, 20, 1, 2)

    def test_overlays_merge(self):
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        box.put(("xy_draw", "t", 0, True, ["a"]))
        box.put(("xy_draw", "t", 0, False, ["b"]))
        ((tag, msg),) = box.get_all()
        assert msg == ("xy_draw", "t", 0, True, ["a", "b"])

    def test_tags_separate(self):
        from hipercam.plotting.qt.protocol import Outbox

        box = Outbox()
        box.put(("frame", "t", 0, "a", 0, 1, True, []), tag=1)
        box.put(("frame", "t", 0, "b", 0, 1, True, []), tag=2)
        assert len(box.get_all()) == 2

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
        assert box.wait_empty(5)
        assert len(got) == 5
        thread.join()


@pytest.mark.skipif(not HAVE_PYQTGRAPH, reason="needs pyqtgraph")
class TestQtBackend:
    """The pyqtgraph backend, run on Qt's offscreen platform."""

    @pytest.fixture(autouse=True)
    def setup(self, tmp_path, monkeypatch):
        if "QT_QPA_PLATFORM" not in os.environ:
            monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
        self.tmp = tmp_path
        monkeypatch.chdir(tmp_path)
        yield
        from hipercam.plotting.qt import client

        # In-process devices retain named windows after close.
        for transport in client._inprocess.values():
            dispatcher = transport.dispatcher
            for win in dispatcher.windows.values():
                win.close()
                win.deleteLater()
            dispatcher.windows.clear()
            dispatcher.owners.clear()
            transport.app.processEvents()

    def _load(self, path):
        import matplotlib.image as mpimg

        return mpimg.imread(path)

    def test_sync_processes_pending_layout(self):
        from pyqtgraph.Qt import QtCore

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("sync/xs", backend="pyqtgraph")
        events = []

        class Receiver(QtCore.QObject):
            def event(self, event):
                if event.type() == QtCore.QEvent.Type.User:
                    QtCore.QCoreApplication.postEvent(
                        self, QtCore.QEvent(QtCore.QEvent.Type.LayoutRequest)
                    )
                elif event.type() == QtCore.QEvent.Type.LayoutRequest:
                    events.append("layout")
                return super().event(event)

        receiver = Receiver()
        QtCore.QCoreApplication.postEvent(
            receiver, QtCore.QEvent(QtCore.QEvent.Type.User)
        )
        dev.transport.sync()
        assert events == ["layout"]
        dev.close()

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
        assert img.shape[:2] == (340, 680)
        # plenty of non-white (image) pixels
        assert np.mean(img[:, :, :3].sum(axis=2) < 2.9) > 0.1

    def test_svg(self):
        dev = plotting.open_device("lc.svg/svg", 6, 4)
        (panel,) = dev.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
        panel.series(2, 3).append(np.arange(10.0), np.linspace(0, 1, 10), 0.05, 17)
        dev.close()
        root = ET.parse("lc.svg").getroot()
        ns = {"svg": "http://www.w3.org/2000/svg"}
        assert root.tag == "{http://www.w3.org/2000/svg}svg"
        assert root.findall(".//svg:clipPath", ns)
        assert root.findall(".//svg:text", ns)
        assert any("clip-path" in element.attrib for element in root.iter())
        assert root.findall(".//svg:path", ns) or root.findall(".//svg:polyline", ns)

    def test_svg_image(self):
        dev = plotting.open_device("im.svg/svg", 8, 4, backend="pyqtgraph")
        (panel,) = dev.image_panels(["CCD"], 1, 0.5, 512.5, 0.5, 384.5)
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        panel.apertures(pdat.make_ccdaper())
        dev.close()
        root = ET.parse("im.svg").getroot()
        ns = {"svg": "http://www.w3.org/2000/svg"}
        assert root.findall(".//svg:image", ns)
        assert root.findall(".//svg:clipPath", ns)
        assert any("clip-path" in element.attrib for element in root.iter())

    def test_reduction(self):
        from hipercam.reduction import ReductionPlotter

        rf = pdat.make_rfile(ldevice="lc.png/png", lwidth=8, lheight=6)
        plotter = ReductionPlotter(
            rf,
            ["1", "2"],
            2,
            None,
            implot=False,
            lplot=True,
            psfplot=False,
            tkeep=5.0,
            backend="pyqtgraph",
        )
        for results in pdat.make_results(300, 2):
            plotter.update(results)
        win = plotter.lcdev.transport.dispatcher.owners[plotter.lcdev.token]
        top = win.xy_panels[0].plot.getViewBox()
        plotter.close()
        (x1, x2), (y1, y2) = top.viewRange()
        assert (x1, x2) == (5.0, 10.0)
        assert top.state["yInverted"]
        assert os.path.getsize("lc.png") > 10000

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
                QtCore.QEvent.Type.KeyPress,
                QtCore.Qt.Key.Key_A,
                QtCore.Qt.KeyboardModifier.NoModifier,
                "a",
            )
            QtWidgets.QApplication.postEvent(win, event)

        QtCore.QTimer.singleShot(50, press)
        assert panel.cursor(100.0, 200.0) == (100.0, 200.0, "a")
        assert win.active_cursor is None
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
                    Qt.KeyboardModifier.ShiftModifier
                    if shift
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
        assert x1 <= 100.5 and x2 >= 199.5 and y1 <= 100.5 and y2 >= 179.5
        assert x2 - x1 < 250
        assert y2 - y1 < 200
        assert vb2.viewRange() == vb1.viewRange()

        # plain drag pans: same size, shifted
        before = vb1.viewRange()
        self._drag(vb1, (150, 150), (140, 150), shift=False)
        (x1, x2), (y1, y2) = vb1.viewRange()
        assert round(abs((x2 - x1) - (before[0][1] - before[0][0])), 7) == 0
        assert round(abs(x1 - (before[0][0] + 10)), 7) == 0

        self._double_click(win, vb2)
        for vb in (vb1, vb2):
            (x1, x2), (y1, y2) = vb.viewRange()
            assert x1 <= 0.5 and x2 >= 512.5 and y1 <= 0.5 and y2 >= 384.5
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
            assert round(abs(got - want), 6) == 0
        assert bottom.viewRange()[0] == [x1, x2]
        assert bottom.viewRange()[1] == [0.0, 5.0]

        self._double_click(win, bottom)
        assert top.viewRange() == [[0.0, 10.0], [0.0, 1.0]]
        assert bottom.viewRange() == [[0.0, 10.0], [0.0, 5.0]]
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
        assert win.isVisible()
        QtTest.QTest.keyClick(
            win, QtCore.Qt.Key.Key_W, QtCore.Qt.KeyboardModifier.ControlModifier
        )
        QtWidgets.QApplication.processEvents()
        assert win.closed
        assert not win.isVisible()
        dev.close()

    def _key(self, win, char):
        from pyqtgraph.Qt import QtCore, QtGui

        win.keyPressEvent(
            QtGui.QKeyEvent(
                QtCore.QEvent.Type.KeyPress,
                QtCore.Qt.Key.Key_Space,
                QtCore.Qt.KeyboardModifier.NoModifier,
                char,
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
        assert dev.live_events
        vb = win.image_panels[1].plot.getViewBox()
        target = vb.mapViewToScene(QtCore.QPointF(200.0, 100.0))

        def act():
            win._mouse_moved(target)
            self._key(win, "x")

        QtCore.QTimer.singleShot(50, act)
        pid, x, y, key = dev.cursor(10.0, 10.0, 0)
        # (the layout may still be settling, so allow a few pixels)
        assert (pid, key) == (1, "x")
        assert abs(x - 200.0) < 5
        assert abs(y - 100.0) < 5

        # no cursor active: the key is queued, and collected once
        assert dev.events() == []
        self._key(win, " ")
        events = dev.events()
        assert len(events) == 1
        assert (events[0][0], events[0][3]) == (1, " ")
        assert abs(events[0][1] - 200.0) < 5
        assert dev.events() == []
        dev.close()

    def test_colour_map(self):
        from hipercam.plotting import cmaps
        from hipercam.plotting.qt.fastitems import FastImageItem

        assert cmaps.lut("Greys") is cmaps.GREY
        assert cmaps.lut(None) is cmaps.GREY
        with pytest.raises(ValueError):
            cmaps.lut("no-such-map")
        hot = cmaps.lut("hot")
        assert hot.shape == (256, 3)
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("7/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["1"], 1, 0.5, 512.5, 0.5, 384.5, cmap="hot")
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        dev.transport.sync()
        view = dev.transport.dispatcher.windows["7"].image_panels[0]
        item = [i for i in view.images if isinstance(i, FastImageItem)][0]
        assert np.array_equal(item.lut, cmaps.to_argb32(hot))
        dev.close()

    def test_rtplot_profile_fits(self):
        # targets in two CCDs, a one-off fit with the space bar, the radial
        # profile and FWHM history plots
        from hipercam.plotting.qt import client
        from hipercam.scripts.rtplot import rtplot

        write_frames(4)
        clicks = iter(
            [
                (0, 81.0, 61.0, "a"),
                (1, 340.0, 260.0, " "),
                (0, 400.0, 300.0, "a"),
                (0, 0.0, 0.0, "q"),
            ]
        )
        calls = []
        real_events = client.QtDevice.events

        def events(dev):
            calls.append(real_events(dev))
            return [(1, 79.0, 59.0, " ")] if len(calls) == 2 else []

        env = {
            "HIPERCAM_PLOT_INPROCESS": "1",
            "HIPERCAM_PLOT_NOHOLD": "1",
            "HIPERCAM_ENV": str(self.tmp),
        }
        with (
            mock.patch.dict(os.environ, env),
            mock.patch.object(client.QtDevice, "cursor", lambda *args: next(clicks)),
            mock.patch.object(client.QtDevice, "events", events),
            mock.patch("builtins.print") as printed,
        ):
            rtplot(
                [
                    "rtplot",
                    "device=11/xs",
                    "defect=none",
                    "cmap=viridis",
                    "profit=yes",
                    "fdevice=12/xs",
                    "fwdevice=13/xs",
                    "fwnmax=2",
                    "fwymax=2",
                    "fwhm=5",
                ]
                + RTPLOT_ARGS
            )
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        assert "2 targets selected" in out
        assert "no target added" in out  # the miss
        assert "one-off profile fit" in out
        # the targets are in different CCDs, so no angle
        assert "From target 1 to 2" not in out
        assert calls[0] == []  # the real message path works
        windows = client._inprocess[False].dispatcher.windows
        assert len(windows["12"].xy_panels) == 2  # one per target
        (fwhm,) = windows["13"].xy_panels
        assert [len(s.data) for s in fwhm.series] == [4, 4]
        assert round(abs(fwhm.series[0].data.f[-1] - 3.9), 1) == 0
        # scrolled along by one frame; Y extended to show FWHMs > fwymax
        (x1, x2), (y1, y2) = fwhm.plot.getViewBox().viewRange()
        assert (x1, x2) == (1.0, 5.0)
        assert y2 > 4.87
        # new windows take the shapes suited to the plots
        from hipercam.scripts.rtplot import FIT_SIZE, FWHM_SIZE

        for name, (w, h) in (("12", FIT_SIZE), ("13", FWHM_SIZE)):
            ratio = windows[name].width() / windows[name].height()
            assert round(abs(ratio - w / h), 2) == 0

    @pytest.mark.parametrize(
        "fwnmax, frames, limits",
        [
            (-1, list(range(1, 8)), (0.0, 8.0)),
            (0, list(range(1, 8)), (0.0, 8.0)),
            (1, list(range(1, 8)), (0.0, 8.0)),
            (2, list(range(4, 8)), (4.0, 8.0)),
        ],
    )
    def test_rtplot_fwhm_history_limits(self, fwnmax, frames, limits):
        from hipercam.plotting.qt import client
        from hipercam.scripts.rtplot import rtplot

        write_frames(7)
        clicks = iter([(0, 81.0, 61.0, "a"), (0, 0.0, 0.0, "q")])
        env = {
            "HIPERCAM_PLOT_INPROCESS": "1",
            "HIPERCAM_PLOT_NOHOLD": "1",
            "HIPERCAM_ENV": str(self.tmp),
        }
        with (
            mock.patch.dict(os.environ, env),
            mock.patch.object(client.QtDevice, "cursor", lambda *args: next(clicks)),
        ):
            rtplot(
                [
                    "rtplot",
                    "device=11/xs",
                    "defect=none",
                    "profit=yes",
                    "fdevice=12/xs",
                    "fwdevice=13/xs",
                    f"fwnmax={fwnmax}",
                    "fwhm=5",
                ]
                + RTPLOT_ARGS
            )
        (fwhm,) = client._inprocess[False].dispatcher.windows["13"].xy_panels
        (series,) = fwhm.series
        assert list(series.data.t) == frames
        (x1, x2), _ = fwhm.plot.getViewBox().viewRange()
        assert (x1, x2) == limits

    def test_rtplot_angle(self):
        # two targets in the same CCD: the angle between them is reported
        from hipercam.scripts.rtplot import rtplot

        write_frames(2)
        clicks = iter(
            [(0, 81.0, 61.0, "a"), (0, 340.0, 260.0, "a"), (0, 0.0, 0.0, "q")]
        )
        env = {
            "HIPERCAM_PLOT_INPROCESS": "1",
            "HIPERCAM_PLOT_NOHOLD": "1",
            "HIPERCAM_ENV": str(self.tmp),
        }
        from hipercam.plotting.qt import client

        with (
            mock.patch.dict(os.environ, env),
            mock.patch.object(client.QtDevice, "cursor", lambda *args: next(clicks)),
            mock.patch("builtins.print") as printed,
        ):
            rtplot(
                [
                    "rtplot",
                    "device=11/xs",
                    "defect=none",
                    "profit=yes",
                    "fdevice=12/xs",
                    "fwdevice=13/xs",
                    "fwnmax=10",
                    "fwhm=5",
                ]
                + RTPLOT_ARGS
            )
        out = "\n".join(" ".join(map(str, c.args)) for c in printed.call_args_list)
        assert "From target 1 to 2" in out

    def test_limits_keep_zoom(self):
        # setting X limits or panning keeps the user's zoom in Y and X
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device(
                "14/xs", backend="pyqtgraph", default_size=(6, 3)
            )
        (panel,) = dev.xy_panels([PanelSpec("y", 0, 10, 0, 100)], "x")
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["14"]
        assert round(abs(win.width() / win.height() - 2.0), 2) == 0
        vb = win.xy_panels[0].plot.getViewBox()
        vb.setRange(xRange=(2, 4), yRange=(20, 30), padding=0)  # user zoom
        panel.set_limits(x1=5, x2=15)
        dev.transport.sync()
        assert vb.viewRange() == [[5.0, 15.0], [20.0, 30.0]]
        vb.setRange(xRange=(6, 8), padding=0)
        panel.pan(3)
        dev.transport.sync()
        assert vb.viewRange()[0] == [9.0, 11.0]
        dev.close()
        # an existing window keeps its size
        win.resize(500, 400)
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device(
                "14/xs", backend="pyqtgraph", default_size=(6, 3)
            )
        dev.transport.sync()
        assert (win.width(), win.height()) == (500, 400)
        dev.close()

    def test_minmax_decimate(self):
        from hipercam.plotting.qt.fastitems import minmax_decimate

        t = np.arange(1005.0)
        f = np.sin(t / 30)
        f[500] = 10.0
        f[700] = -10.0
        td, fd = minmax_decimate(t, f, 100)
        assert len(td) <= 2 * 100 + 10
        assert fd.max() == 10.0
        assert fd.min() == -10.0
        assert np.all(np.diff(td) > 0)  # order kept
        assert list(td[-5:]) == [1000.0, 1001.0, 1002.0, 1003.0, 1004.0]
        assert minmax_decimate(t[:50], f[:50], 100)[0].size == 50

    def test_stride_slice(self):
        from hipercam.plotting.qt.fastitems import stride_slice

        assert stride_slice(50, 7, 100) == slice(0, 50, 1)
        # step: the smallest power of two leaving at most nmax
        sl = stride_slice(1000, 0, 100)
        assert sl.step == 16
        assert len(range(1000)[sl]) <= 100
        # anchored on the absolute index: the same points as the range moves
        a = set(range(1000)[stride_slice(1000, 0, 100)])
        b = {i + 37 for i in range(1000)[stride_slice(1000, 37, 100)]}
        assert all(i % 16 == 0 for i in a | b)
        assert a & set(range(37, 1000)) == b & set(range(1000))

    def test_argb_kernel(self):
        from hipercam.plotting.qt.fastitems import GREY_ARGB, _to_argb

        img = np.array([[0.0, 50.0, 100.0, 200.0, np.nan]], dtype=np.float32)
        out = np.empty((1, 5), dtype=np.uint32)
        _to_argb(img, 1, 1, np.float32(0.0), np.float32(2.55), GREY_ARGB, out)
        grey = out & 0xFF
        # low white, high black, NaN black
        assert list(grey[0]) == [255, 128, 0, 0, 0]
        assert np.all(out >> 24 == 0xFF)
        out2 = np.empty((1, 3), dtype=np.uint32)
        _to_argb(img, 1, 2, np.float32(0.0), np.float32(2.55), GREY_ARGB, out2)
        assert list(out2[0] & 0xFF) == [255, 0, 0]
        # an arbitrary colour table
        lut = np.arange(256, dtype=np.uint32) * 7
        _to_argb(img, 1, 1, np.float32(0.0), np.float32(2.55), lut, out)
        assert list(out[0]) == [0, 127 * 7, 255 * 7, 255 * 7, 255 * 7]

    def test_argb_cpp(self):
        from hipercam.plotting.qt import fastitems

        assert fastitems.HAVE_CPP, "C++ extension _display_cpp not built"
        lut = fastitems.GREY_ARGB
        rng = np.random.default_rng(2)
        img = rng.normal(500, 200, (300, 401)).astype(np.float32)
        for s in (1, 3):
            shape = ((300 + s - 1) // s, (401 + s - 1) // s)
            out = np.empty(shape, dtype=np.uint32)
            fastitems._to_argb(img, s, s, np.float32(100.0), np.float32(0.5), lut, out)
            ref = np.clip(255.0 - (img[::s, ::s] - 100.0) * 0.5, 0, 255).astype(int)
            assert np.abs((out & 0xFF).astype(int) - ref).max() <= 1
        with pytest.raises(TypeError):
            fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut, np.empty((300, 401), np.int32))
        with pytest.raises(RuntimeError):
            fastitems._to_argb(img, 1, 1, 0.0, 1.0, lut, np.empty((3, 4), np.uint32))
        with pytest.raises(RuntimeError):
            fastitems._to_argb(
                img, 1, 1, 0.0, 1.0, lut[:10], np.empty((300, 401), np.uint32)
            )

    def test_image_orientation(self):
        # high values (black) at the top, row 0 at the bottom
        from hipercam.ccd import CCD
        from hipercam.group import Group
        from hipercam.window import Window, Winhead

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
        assert dark.mean() < light.mean()  # dark rows nearer the top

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
        assert items
        assert max(items[0].strides) > 1
        view.plot.getViewBox().setRange(xRange=(1, 50), yRange=(1, 40), padding=0)
        dev.transport.sync()
        assert items[0].strides == (1, 1)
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
        assert type(vb.state["yInverted"]) is bool
        vb.menu.updateState()
        (panel,) = dev.xy_panels([PanelSpec("f", lo, hi, hi, lo)], "t")
        dev.transport.sync()
        vb = win.xy_panels[0].vb
        assert type(vb.state["yInverted"]) is bool
        vb.menu.updateState()
        dev.close()

    @pytest.mark.parametrize("selection", ["scene", "plot"])
    def test_context_menu_svg_export(self, selection):
        from pyqtgraph.Qt import QtSvg, QtWidgets

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("svg-menu/xs", backend="pyqtgraph")
        panel, _ = dev.xy_panels(
            [PanelSpec("Flux", 0, 10, 0, 1), PanelSpec("Other", 0, 10, 0, 1)],
            "Time",
        )
        panel.series(2, 3).append(np.arange(10.0), np.linspace(0, 1, 10), 0.05, 17)
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["svg-menu"]
        scene = win.scene()
        scene.contextMenuItem = win.xy_panels[0].plot
        scene.contextMenu[0].trigger()
        dialog = scene.exportDialog
        if selection == "scene":
            dialog.ui.itemTree.setCurrentItem(dialog.ui.itemTree.topLevelItem(0))
        for n in range(dialog.ui.formatList.count()):
            item = dialog.ui.formatList.item(n)
            if item.expClass.Name == "Scalable Vector Graphics (SVG)":
                dialog.ui.formatList.setCurrentItem(item)
                break
        else:
            pytest.fail("SVG export format missing")

        exporter = dialog.currentExporter
        assert exporter.item is (scene if selection == "scene" else win.xy_panels[0].plot)
        exporter.params["width"] = 400
        path = self.tmp / f"menu-{selection}.svg"
        with mock.patch.object(QtWidgets.QMessageBox, "critical") as error:
            dialog.ui.exportBtn.click()
            exporter.fileDialog.fileSelected.emit(str(path)[:-4])
            exporter.fileDialog.close()
        error.assert_not_called()
        clipboard = mock.Mock()
        with mock.patch.object(QtWidgets.QApplication, "clipboard", return_value=clipboard):
            dialog.ui.copyBtn.click()
        copied = bytes(clipboard.setMimeData.call_args.args[0].data("image/svg+xml"))
        assert ET.fromstring(copied).tag == "{http://www.w3.org/2000/svg}svg"
        if hasattr(QtSvg.QSvgGenerator, "SvgVersion"):
            unscaled = ET.fromstring(exporter.export(toBytes=True))
            assert any(
                element.get("vector-effect") == "non-scaling-stroke"
                for element in unscaled.iter()
            )
            exporter.params["scaling stroke"] = True
            scaled = ET.fromstring(exporter.export(toBytes=True))
            assert not any(
                element.get("vector-effect") == "non-scaling-stroke"
                for element in scaled.iter()
            )
        root = ET.parse(path).getroot()
        ns = {"svg": "http://www.w3.org/2000/svg"}
        assert root.tag == "{http://www.w3.org/2000/svg}svg"
        assert float(root.attrib["viewBox"].split()[2]) == 400
        assert root.findall(".//svg:clipPath", ns)
        texts = ["".join(element.itertext()).strip() for element in root.findall(".//svg:text", ns)]
        assert "Flux" in texts
        if selection == "scene":
            assert "Other" in texts
        assert root.findall(".//svg:path", ns) or root.findall(".//svg:polyline", ns)
        dialog.close()
        dev.close()

    @pytest.mark.parametrize("kind", ["svg", "png"])
    def test_context_menu_image_export(self, kind):
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("image-menu/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["CCD"], 1, 0.5, 512.5, 0.5, 384.5)
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["image-menu"]
        scene = win.scene()
        scene.contextMenuItem = win.image_panels[0].plot
        scene.contextMenu[0].trigger()
        dialog = scene.exportDialog
        prefix = "Scalable Vector Graphics" if kind == "svg" else "Image File"
        for n in range(dialog.ui.formatList.count()):
            item = dialog.ui.formatList.item(n)
            if item.expClass.Name.startswith(prefix):
                dialog.ui.formatList.setCurrentItem(item)
                break
        else:
            pytest.fail(f"{kind} export format missing")
        exporter = dialog.currentExporter
        path = self.tmp / f"menu-image.{kind}"
        dialog.ui.exportBtn.click()
        exporter.fileDialog.fileSelected.emit(str(path))
        exporter.fileDialog.close()
        if kind == "svg":
            root = ET.parse(path).getroot()
            ns = {"svg": "http://www.w3.org/2000/svg"}
            assert root.findall(".//svg:image", ns)
            assert root.findall(".//svg:clipPath", ns)
        else:
            assert self._load(path).size > 0
        dialog.close()
        dev.close()

    def test_context_menu_svg_save_error(self):
        from pyqtgraph.Qt import QtSvg, QtWidgets

        if not hasattr(QtSvg.QSvgGenerator, "SvgVersion"):
            pytest.skip("Qt 5 uses pyqtgraph's SVG exporter")
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("svg-error/xs", backend="pyqtgraph")
        dev.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)], "Time")
        dev.transport.sync()
        win = dev.transport.dispatcher.windows["svg-error"]
        scene = win.scene()
        scene.contextMenuItem = win.xy_panels[0].plot
        scene.contextMenu[0].trigger()
        dialog = scene.exportDialog
        for n in range(dialog.ui.formatList.count()):
            item = dialog.ui.formatList.item(n)
            if item.expClass.Name == "Scalable Vector Graphics (SVG)":
                dialog.ui.formatList.setCurrentItem(item)
                break
        else:
            pytest.fail("SVG export format missing")
        exporter = dialog.currentExporter
        with mock.patch.object(QtWidgets.QMessageBox, "critical") as error:
            dialog.ui.exportBtn.click()
            exporter.fileDialog.fileSelected.emit(str(self.tmp / "missing" / "out.svg"))
            exporter.fileDialog.close()
        assert error.call_args.args[1] == "SVG export failed"
        assert "out.svg" in error.call_args.args[2]
        dialog.close()
        dev.close()

    def test_linked_image_panels(self):
        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("6/xs", backend="pyqtgraph")
        panels = dev.image_panels(["1", "2", "3"], 2, 0.5, 512.5, 0.5, 384.5)
        mccd = pdat.make_mccd(nccd=3)
        for panel, ccd in zip(panels, mccd.values()):
            panel.plot_ccd(ccd, "p", 5, 99)
        dev.transport.sync()
        views = [
            p.plot.getViewBox()
            for p in dev.transport.dispatcher.windows["6"].image_panels
        ]
        views[1].setRange(xRange=(100, 200), yRange=(50, 150), padding=0)
        (x1, x2), (y1, y2) = views[1].viewRange()
        for vb in (views[0], views[2]):
            (a1, a2), (b1, b2) = vb.viewRange()
            assert round(abs(a1 - x1), 3) == 0
            assert round(abs(a2 - x2), 3) == 0
            assert round(abs(b1 - y1), 3) == 0
            assert round(abs(b2 - y2), 3) == 0
        views[2].translateBy(x=30, y=-20)
        assert round(abs(views[0].viewRange()[0][0] - (x1 + 30)), 3) == 0
        assert round(abs(views[1].viewRange()[1][0] - (y1 - 20)), 3) == 0
        dev.close()

    def test_window_labels_hidden_out_of_view(self):
        from hipercam.plotting.qt.scene import FreeText

        with mock.patch.dict(os.environ, {"HIPERCAM_PLOT_INPROCESS": "1"}):
            dev = plotting.open_device("5/xs", backend="pyqtgraph")
        (panel,) = dev.image_panels(["1"], 1, 0.5, 512.5, 0.5, 384.5)
        panel.plot_ccd(pdat.make_ccd(), "p", 5, 99)
        dev.transport.sync()
        view = dev.transport.dispatcher.windows["5"].image_panels[0]
        labels = {
            lab.item.text(): lab for lab in view.static if isinstance(lab, FreeText)
        }
        assert sorted(labels) == ["E1", "F1"]
        assert all(lab.item.isVisible() for lab in labels.values())
        # zoom on window F1 (lower-left corner at 280.5, 200.5): E1's corner
        # (20.5, 10.5) goes out of view
        vb = view.plot.getViewBox()
        vb.setRange(xRange=(250, 480), yRange=(180, 360), padding=0)
        dev.transport.sync()  # the view updates its transform when painting
        assert not labels["E1"].item.isVisible()
        assert labels["F1"].item.isVisible()
        view.reset_range()
        dev.transport.sync()
        assert labels["E1"].item.isVisible()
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
                assert transport.sync() == ("sync",)
                path = os.path.abspath("server.png")
                assert transport.call(("save", dev.token, path)) == ("saved", path)
                assert os.path.getsize(path) > 10000
                dev.close()
                # a second device re-uses the server and the window
                dev = plotting.open_device("3/xs", backend="pyqtgraph")
                assert dev.transport is transport
                dev.close()
            finally:
                assert client.stop_server()
                client._socket = saved
                import shutil

                shutil.rmtree(sockdir, ignore_errors=True)
