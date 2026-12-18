"""Tests of the Target class."""

import pytest

from hipercam import Target

PARAMS = dict(
    xcen=51.0,
    ycen=65.0,
    height=113.0,
    fwhm1=4.5,
    fwhm2=5.5,
    angle=40.0,
    beta=4.0,
    fmin=0.001,
)


@pytest.fixture
def targ():
    return Target(*PARAMS.values())


@pytest.mark.parametrize("attr", list(PARAMS))
def test_target_attribute(targ, attr):
    assert getattr(targ, attr) == PARAMS[attr]


def test_target_copy(targ):
    assert targ.copy().height == targ.height
