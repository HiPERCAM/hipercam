"""Tests of almost every Window method and attribute. If any of these fail,
something is badly wrong."""

import copy
import operator

import numpy as np
import pytest
from astropy.io import fits

from hipercam import Window, Winhead


@pytest.fixture
def win1():
    return Winhead(31, 41, 3, 4, 1, 2)


@pytest.fixture
def wind1(win1):
    return Window(win1, np.ones((win1.ny, win1.nx)))


@pytest.fixture
def wind3(wind1):
    """A Window deliberately incompatible with wind1."""
    wind = copy.deepcopy(wind1)
    wind.llx += 1
    return wind


def test_windat_size(win1, wind1):
    assert wind1.size == win1.nx * win1.ny


def test_windat_win(win1, wind1):
    assert isinstance(wind1, Winhead)
    assert wind1 == win1


def test_windat_set_const(wind3):
    wind3.set_const(10.0)
    assert wind3.data[0, 0] == 10.0


def test_windat_copy(wind1):
    wind = wind1.copy()
    wind.data[0, 0] += 10
    assert wind.data[0, 0] == wind1.data[0, 0] + 10


def test_windat_nx_ny(win1, wind1):
    wind1.data = np.ones((win1.ny + 1, win1.nx + 1))
    assert wind1.nx == win1.nx + 1
    assert wind1.ny == win1.ny + 1


def test_windat_add_noise():
    """Rather crude test this, but it should pick up disasters"""
    win = Winhead(1, 1, 100, 100, 1, 1)
    wind = Window(win, np.zeros((win.ny, win.nx)))
    wind.add_noise(1.0, 1.0)
    npix = wind.size
    assert abs(wind.mean()) < 7.0 / np.sqrt(npix)
    assert abs(wind.std() - 1.0) < 7.0 / np.sqrt(2 * np.sqrt(npix))


def test_windat_whdu(wind1):
    hdu = wind1.whdu()
    assert isinstance(hdu, fits.ImageHDU)
    for key in ("LLX", "LLY", "XBIN", "YBIN"):
        assert key in hdu.header


def test_windat_rhdu(wind1):
    wind = Window.rhdu(wind1.whdu())
    assert wind == wind1
    np.testing.assert_array_equal(wind.data, wind1.data)


def test_windat_min(wind3):
    wind3.set_const(0.0)
    wind3.data[0, 0] = -1.0
    assert wind3.min() == -1.0


def test_windat_max(wind3):
    wind3.set_const(0.0)
    wind3.data[0, 0] = 1.0
    assert wind3.max() == 1.0


def test_windat_mean(wind3):
    wind3.set_const(0.0)
    wind3.data[0, 0] = 1.0
    wind3.data[0, 1] = -1.0
    assert wind3.mean() == 0.0


def test_windat_std():
    wind = Window(Winhead(1, 1, 2, 2, 1, 1), np.array([[-1.0, -1.0], [1.0, 1.0]]))
    assert wind.std() == 1.0


def test_windat_percentile():
    data = np.array([[-1.0, -1.0, -1.0], [-1.0, 0.0, 1.0], [1.0, 1.0, 1.0]])
    wind = Window(Winhead(1, 1, 3, 3, 1, 1), data)
    assert wind.percentile(50.0) == 0.0


@pytest.mark.parametrize(
    "op,start,const,with_const,with_self",
    [
        (operator.iadd, 1.0, 1.0, 2.0, 4.0),
        (operator.isub, 10.0, 1.0, 9.0, 0.0),
        (operator.imul, 10.0, 2.0, 20.0, 400.0),
        (operator.itruediv, 21.0, 2.0, 10.5, 1.0),
        (operator.add, 1.0, 1.0, 2.0, 4.0),
        (operator.sub, 10.0, 1.0, 9.0, 0.0),
        (operator.mul, 2.0, 2.0, 4.0, 16.0),
        (operator.truediv, 6.0, 2.0, 3.0, 1.0),
    ],
    ids=lambda v: v.__name__ if callable(v) else None,
)
def test_windat_arithmetic(wind3, op, start, const, with_const, with_self):
    """Window op constant, then Window op Window."""
    wind3.set_const(start)
    wind3 = op(wind3, const)
    assert wind3.data[0, 0] == with_const
    wind3 = op(wind3, wind3)
    assert wind3.data[0, 0] == with_self


@pytest.mark.parametrize(
    "op,start,const,expected",
    [
        (operator.add, 1.0, 1.0, 2.0),
        (operator.sub, 1.0, 10.0, 9.0),
        (operator.mul, 2.0, 10.0, 20.0),
        (operator.truediv, 2.0, 10.0, 5.0),
    ],
    ids=lambda v: f"r{v.__name__}" if callable(v) else None,
)
def test_windat_reflected(wind3, op, start, const, expected):
    """constant op Window."""
    wind3.set_const(start)
    assert op(const, wind3).data[0, 0] == expected
