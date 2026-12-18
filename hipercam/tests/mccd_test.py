"""Tests of MCCD methods and attributes."""

import copy

import numpy as np
import pytest
from astropy.io import fits

from hipercam import CCD, MCCD, Window, Winhead

LEVEL1 = 10.0
LEVEL3 = 20.0


@pytest.fixture
def mccd():
    head = fits.Header()
    head["OBJECT"] = ("Fake 1", "Name")
    head["FILTER"] = ("r", "Filter")
    win1 = Winhead(31, 41, 5, 5, 1, 2, head=head)
    wind1 = Window(win1, np.full((win1.ny, win1.nx), LEVEL1))

    win2 = Winhead(250, 561, 5, 5, 1, 2)
    wind2 = Window(win2, np.full((win2.ny, win2.nx), LEVEL3))

    ccd1 = CCD((("1", wind1), ("3", wind2)), 2048, 1024)
    ccd2 = ccd1.copy()
    ccd2.head["FILTER"] = ("g", "Filter")

    head = fits.Header()
    head["TEST"] = "This is HiPERCAM"
    return MCCD((("3", ccd1), ("5", ccd2)), head)


@pytest.mark.parametrize(
    "copier", [MCCD.copy, copy.copy, copy.deepcopy], ids=["copy", "copy.copy", "deepcopy"]
)
def test_mccd_copy(mccd, copier):
    mccd_copy = copier(mccd)
    mccd_copy["3"]["1"].data[0, 0] = 0.0
    assert mccd["3"]["1"].data[0, 0] == LEVEL1
