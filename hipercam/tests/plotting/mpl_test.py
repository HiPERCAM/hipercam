"""
Tests of hipercam.plotting.mpl, the matplotlib plotting of the interactive
tools (hplot, setaper, ...), on matplotlib's Agg backend.
"""

import os

import matplotlib.pyplot as plt
import pytest

from hipercam.plotting import mpl
from hipercam.plotting.scaling import intensity_limits
from hipercam.tests.plotting import data as pdat


@pytest.mark.parametrize(
    "iset, ilim, region",
    [
        ("d", (1.0, 2.0), None),
        ("d", None, None),
        ("p", (5.0, 95.0), (10, 200, 10, 150)),
        ("p", None, None),
        ("a", None, None),
    ],
)
def test_plot_frame_limits(iset, ilim, region):
    # the frame passes its (iset, ilim, region) on to intensity_limits
    mccd = pdat.make_mccd()
    ccd = mccd["1"]
    expect = {
        "d": ilim or (0.0, 1000.0),
        "p": intensity_limits(ccd, "p", (5, 95), region),
        "a": (ccd.min(), ccd.max()),
    }[iset]
    fig, axs = mpl.plot_frame(mccd, "1", iset=iset, ilim=ilim, region=region)
    try:
        assert axs["1"].images[0].get_clim() == expect
    finally:
        plt.close(fig)


def test_store_window(workdir, stored_defaults):
    # the Agg backend cannot tell the position, so only the size is stored
    fig = plt.figure(figsize=(4, 3))
    try:
        assert mpl.store_window(fig, "cmd", [], "fw") == (4.0, 3.0, 0, 0)
    finally:
        plt.close(fig)
    assert stored_defaults("cmd", ["fwwidth", "fwheight"]) == [4.0, 3.0]


def test_plot_profile_fit():
    # Pfit has no drawing code; matplotlib draws it with plot_profile_fit
    from hipercam.fitting import Pfit

    assert not hasattr(Pfit, "plot")
    pfit = Pfit("1", "E", 100.0, 120.0, 11.0, 6.0, 5.0)
    fig, ax = plt.subplots()
    try:
        dot, circ, sbox = mpl.plot_profile_fit(ax, pfit)
        assert tuple(dot.get_xydata()[0]) == (100.0, 120.0)
        assert (circ.center, circ.radius) == ((100.0, 120.0), 6.0)
        assert list(sbox.get_xdata()) == [89.0, 111.0, 111.0, 89.0, 89.0]
    finally:
        plt.close(fig)


def test_hplot(workdir):
    from hipercam.scripts.hplot import hplot

    pdat.make_mccd().write("syn.hcm")
    hplot(["hplot", "syn", "plotfile=syn.png", "ccd=0", "nx=2", "msub=yes",
           "iset=p", "plo=5", "phi=99", "xlo=0.5", "xhi=512.5", "ylo=0.5",
           "yhi=384.5"])
    assert os.path.getsize("syn.png") > 10000
