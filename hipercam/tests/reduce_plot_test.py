import unittest
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import hipercam as hcam
from hipercam.scripts.reduce import LightCurveManager, LightCurveSeries


class PlotConfig(dict):
    position = True
    transmission = True
    seeing = True


def make_config():
    plot = {"ccd": "1", "targ": "a", "dcol": 2, "ecol": 4}
    return PlotConfig(
        general={"lwidth": 6., "lheight": 7., "scale": .5, "skipbadt": True},
        lcplot={"extend_x": 2., "xrange": 0.},
        light={"plot": [dict(plot, comp="b", off=0., fac=1.)], "linear": True,
               "y_fixed": False, "y1": 0., "y2": 0., "extend_y": .1},
        position={"plot": [plot], "height": 1., "x_fixed": False,
                  "x_min": -1., "x_max": 1., "y_fixed": False,
                  "y_min": -1., "y_max": 1., "extend_y": .1},
        transmission={"plot": [plot], "height": .5, "ymax": 120.},
        seeing={"plot": [plot], "height": .5, "y_fixed": False,
                "ymax": 2., "extend_y": .1},
    )


def frame(minute, good=True, flag=0, counts=100.):
    target = {"counts": counts, "countse": 10., "x": 20. + minute, "xe": .1,
              "y": 30. + minute, "ye": .2, "fwhm": 3., "fwhme": .1, "flag": flag}
    comparison = dict(target, counts=50., countse=5., flag=0)
    return (minute, None, None, {"a": target, "b": comparison},
            60000, minute / 1440, good, 1.)


class TestLightCurveManager(unittest.TestCase):
    def setUp(self):
        self.config = make_config()
        with patch.object(LightCurveManager, "show"):
            self.manager = LightCurveManager(self.config, 2.)
        self.manager.fig.canvas.draw()

    def tearDown(self):
        plt.close(self.manager.fig)

    def test_panels_trim_flags_and_redraw(self):
        self.manager.update([("1", [frame(0, good=False), frame(1),
                                     frame(2, flag=hcam.TARGET_NONLINEAR),
                                     frame(5, flag=hcam.TARGET_SATURATED)])])
        self.assertEqual(list(self.manager.axs), ["light", "x", "y", "transmission", "seeing"])
        self.assertEqual(self.manager.tzero, 60000 + 1 / 1440)
        for entries in self.manager.series.values():
            series, markers, errors = entries[0]
            self.assertEqual(len(series.points), 1)
            self.assertEqual(len(markers[2].get_xdata()), 1)
            self.assertEqual(len(errors.get_segments()), 1)
        self.assertAlmostEqual(self.manager.series["x"][0][1][2].get_ydata()[0], 4.)
        self.manager.fig.canvas.draw()
        self.assertIsNotNone(self.manager._bg)
        self.manager.refresh(redraw=True)
        pixels = np.asarray(self.manager.fig.canvas.buffer_rgba())
        red = (pixels[:, :, 0] > 170) & (pixels[:, :, 1] < 80) & (pixels[:, :, 2] < 80)
        self.assertGreater(red.sum(), 0)
        self.assertLessEqual(np.ptp(self.manager.axs["light"].get_xlim()), 2.)

    def test_multiple_ccd_series(self):
        plt.close(self.manager.fig)
        other = dict(self.config["light"]["plot"][0], ccd="2")
        self.config["light"]["plot"].append(other)
        with patch.object(LightCurveManager, "show"):
            self.manager = LightCurveManager(self.config, 0.)
        self.manager.fig.canvas.draw()
        self.manager.update([("1", [frame(0, counts=100.)]),
                             ("2", [frame(0, counts=150.)])])
        first, second = self.manager.series["light"]
        self.assertAlmostEqual(first[0].points[0][1], 2.)
        self.assertAlmostEqual(second[0].points[0][1], 3.)

    def test_configured_time_range(self):
        self.manager.tkeep = 0.
        self.config["lcplot"]["xrange"] = 1.
        self.manager.update([("1", [frame(0), frame(5)])])
        self.assertAlmostEqual(np.ptp(self.manager.axs["light"].get_xlim()), 1.)
        self.assertEqual(len(self.manager.series["light"][0][0].points), 2)

    def test_multiple_ccds_trim_and_empty_artists(self):
        self.manager.update([("1", [frame(0)])])
        self.manager.update([("2", [frame(5)])])
        self.assertEqual(len(self.manager.series["light"][0][0].points), 1)
        self.manager.update([("1", [frame(5, counts=0.)])])
        transmission, markers, errors = self.manager.series["transmission"][0]
        self.assertEqual(len(transmission.points), 0)
        self.assertEqual(len(markers[0].get_xdata()), 0)
        self.assertEqual(len(errors.get_segments()), 0)

    def test_transmission_rescales_only_above_limit(self):
        self.manager.update([("1", [frame(0, counts=100.), frame(1, counts=110.)])])
        series, markers, _ = self.manager.series["transmission"][0]
        self.assertEqual(series.maximum, 100.)
        np.testing.assert_allclose(markers[0].get_ydata(), [100., 110.])
        self.manager.update([("1", [frame(1.5, counts=150.)])])
        self.assertEqual(series.maximum, 150.)
        np.testing.assert_allclose(markers[0].get_ydata(), [200 / 3, 220 / 3, 100])

    def test_magnitudes_fixed_limits_and_no_trimming(self):
        plt.close(self.manager.fig)
        self.config["light"].update(linear=False, y_fixed=True, y1=1., y2=-1.)
        self.config["general"]["skipbadt"] = False
        self.config.position = self.config.transmission = self.config.seeing = False
        with patch.object(LightCurveManager, "show"):
            self.manager = LightCurveManager(self.config, 0.)
        self.manager.fig.canvas.draw()
        self.manager.update([("1", [frame(0, good=False), frame(5)])])
        series, markers, errors = self.manager.series["light"][0]
        self.assertEqual(len(series.points), 2)
        self.assertAlmostEqual(series.points[0][1], -2.5 * np.log10(2))
        self.assertAlmostEqual(series.points[0][2], 2.5 / np.log(10) * np.sqrt(.02))
        self.assertEqual(self.manager.axs["light"].get_ylim(), (1., -1.))
        self.assertEqual(len(markers[0].get_xdata()), 2)
        self.assertEqual(len(errors.get_segments()), 2)

    def test_invalid_flux_and_missing_error_colour(self):
        config = {"targ": "a", "comp": "b", "fac": -2., "off": 1.}
        series = LightCurveSeries("light", config, linear=False)
        data = frame(0)[3]
        data["b"]["counts"] = 0.
        series.add(0., data)
        self.assertFalse(series.points)
        data["b"]["counts"] = 50.
        series.add(1., data)
        self.assertGreater(series.points[0][2], 0.)

        plt.close(self.manager.fig)
        self.config["light"]["plot"][0]["ecol"] = None
        with patch.object(LightCurveManager, "show"):
            self.manager = LightCurveManager(self.config, 0.)
        self.manager.fig.canvas.draw()
        self.manager.update([("1", [frame(0)])])
        self.assertIsNone(self.manager.series["light"][0][2])


if __name__ == "__main__":
    unittest.main()
