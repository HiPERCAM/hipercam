"""Tests of CCD methods and attributes."""

import copy

import numpy as np
import pytest
from astropy.io import fits

from hipercam import CCD, Window, Winhead

LEVEL1 = 10.0
LEVEL3 = 20.0


@pytest.fixture
def ccd():
    head = fits.Header()
    head["OBJECT"] = ("Fake 1", "Name")
    win1 = Winhead(31, 41, 5, 5, 1, 2, head=head)
    wind1 = Window(win1, np.full((win1.ny, win1.nx), LEVEL1))

    win2 = Winhead(250, 561, 5, 5, 1, 2)
    wind2 = Window(win2, np.full((win2.ny, win2.nx), LEVEL3))

    return CCD((("1", wind1), ("3", wind2)), 2048, 1024)


@pytest.mark.parametrize(
    "copier", [CCD.copy, copy.copy, copy.deepcopy], ids=["copy", "copy.copy", "deepcopy"]
)
def test_ccd_copy(ccd, copier):
    ccd_copy = copier(ccd)
    ccd_copy["1"].data[0, 0] = 0.0
    assert ccd["1"].data[0, 0] == LEVEL1


def test_ccd_iadd(ccd):
    ccd += 5.0
    assert ccd["1"].data[0, 0] == LEVEL1 + 5.0
    assert ccd["3"].data[0, 0] == LEVEL3 + 5.0


def test_ccd_isub(ccd):
    ccd -= 5.0
    assert ccd["1"].data[0, 0] == LEVEL1 - 5.0
    assert ccd["3"].data[0, 0] == LEVEL3 - 5.0


def test_ccd_imul(ccd):
    ccd *= 2.0
    assert ccd["1"].data[0, 0] == 2.0 * LEVEL1
    assert ccd["3"].data[0, 0] == 2.0 * LEVEL3


def test_ccd_idiv(ccd):
    ccd /= 2.0
    assert ccd["1"].data[0, 0] == LEVEL1 / 2.0
    assert ccd["3"].data[0, 0] == LEVEL3 / 2.0


def test_ccd_add(ccd):
    result = ccd + 5.0
    assert result["1"].data[0, 0] == LEVEL1 + 5.0
    assert result["3"].data[0, 0] == LEVEL3 + 5.0
