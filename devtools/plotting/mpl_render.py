"""
Renders hipercam.mpl's drawing (CCD, apertures, defects, fringe pairs) to
a PNG with matplotlib's Agg backend, for comparing its look before and
after changes:

    PYTHONPATH=. python devtools/plotting/mpl_render.py out.png
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from hipercam import mpl
from hipercam.fringe import CcdFringePair, FringePair
from hipercam.tests import plotting_data as pdat


def main(path):
    mccd = pdat.make_mccd()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax in (ax1, ax2):
        ax.set_aspect("equal")
        ax.set_xlim(0.5, 512.5)
        ax.set_ylim(0.5, 384.5)
    mpl.pCcd(ax1, mccd["1"], "p", 5.0, 99.5, tlabel="CCD 1")
    mpl.pCcdAper(ax1, pdat.make_ccdaper())
    mpl.pCcd(ax2, mccd["2"], "p", 5.0, 99.5, tlabel="CCD 2")
    mpl.pCcdDefect(ax2, pdat.make_ccddefect())
    fp = CcdFringePair()
    fp["1"] = FringePair(300.0, 250.0, 420.0, 320.0)
    mpl.pCcdFringePair(ax2, fp)
    fig.tight_layout()
    fig.savefig(path, dpi=90)


if __name__ == "__main__":
    main(sys.argv[1])
