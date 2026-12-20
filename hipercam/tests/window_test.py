"""Tests of every Winhead method and attribute. If any of these fail,
something is badly wrong."""

import numpy as np
import pytest

from hipercam import Winhead

PARAMS = dict(llx=3, lly=4, nx=100, ny=200, xbin=1, ybin=2)


@pytest.fixture
def win():
    return Winhead(*PARAMS.values())


@pytest.mark.parametrize("attr", list(PARAMS))
def test_window_attribute(win, attr):
    assert getattr(win, attr) == PARAMS[attr]


def test_window_clash(win):
    other = win.copy()
    other.llx += 1
    with pytest.raises(ValueError):
        win.clash(other)


URX = PARAMS["llx"] + PARAMS["xbin"] * PARAMS["nx"] - 1
URY = PARAMS["lly"] + PARAMS["ybin"] * PARAMS["ny"] - 1


def test_window_urx(win):
    assert win.urx == URX


def test_window_ury(win):
    assert win.ury == URY


def test_window_extent(win):
    assert win.extent() == (
        PARAMS["llx"] - 0.5,
        URX + 0.5,
        PARAMS["lly"] - 0.5,
        URY + 0.5,
    )


def _enlarged(win):
    """Copy of win grown by one binned pixel on every side."""
    big = win.copy()
    big.llx -= win.xbin
    big.nx += 2
    big.lly -= win.ybin
    big.ny += 2
    return big


def _shifted(win):
    """Copy of win moved clear of it in X."""
    other = win.copy()
    other.llx += win.nx * win.xbin
    return other


def test_window_inside(win):
    assert win.inside(_enlarged(win))
    assert not win.inside(_shifted(win))


def test_window_outside(win):
    assert _enlarged(win).outside(win)
    assert not _shifted(win).outside(win)


def test_window_xy():
    win = Winhead(11, 21, 2, 3, 2, 3)
    x, y = win.xy()
    np.testing.assert_array_equal(x, [[11.5, 13.5], [11.5, 13.5], [11.5, 13.5]])
    np.testing.assert_array_equal(y, [[22.0, 22.0], [25.0, 25.0], [28.0, 28.0]])


def test_window_matches(win):
    other = win.copy()
    other.llx += 1
    with pytest.raises(ValueError):
        win.matches(other)


def test_window_copy_eq(win):
    assert win == win.copy()


def test_window_ne(win):
    assert not (win != win.copy())
