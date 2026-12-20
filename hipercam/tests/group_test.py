"""Tests of Group and Agroup methods."""

import numpy as np
import pytest

from hipercam import Agroup, Group, HipercamError, Window, Winhead

VAL1 = 1.0
VAL2 = 10.0


@pytest.fixture
def agroup():
    agroup = Agroup(Window)
    win = Winhead(1, 1, 10, 10, 1, 1)
    agroup["1"] = Window(win, np.full((win.ny, win.nx), VAL1))
    win = Winhead(100, 200, 10, 10, 1, 1)
    agroup["2"] = Window(win, np.full((win.ny, win.nx), VAL2))
    return agroup


def test_group_copy(agroup):
    agroup_copy = agroup.copy()
    agroup_copy["1"].data[0, 0] += 5
    assert agroup_copy["1"].data[0, 0] == agroup["1"].data[0, 0] + 5.0


def test_group_setitem():
    group = Group(Winhead)
    window = Winhead(1, 1, 100, 100, 1, 1)
    with pytest.raises(KeyError):
        group[1] = window
    group["1"] = window
    with pytest.raises(HipercamError):
        group["2"] = 5


def test_agroup_iadd(agroup):
    agroup += 9.0
    assert agroup["1"].data[0, 0] == VAL1 + 9.0
    assert agroup["2"].data[0, 0] == VAL2 + 9.0


def test_agroup_isub(agroup):
    agroup -= 9.0
    assert agroup["1"].data[0, 0] == VAL1 - 9.0
    assert agroup["2"].data[0, 0] == VAL2 - 9.0


def test_agroup_add(agroup):
    result = agroup + 9.0
    assert result["1"].data[0, 0] == VAL1 + 9.0
    assert result["2"].data[0, 0] == VAL2 + 9.0
