import sys
import os

import numpy as np
import matplotlib.pyplot as plt

from trm import cline

import hipercam as hcam
from hipercam.plotting import mpl
from hipercam.cline import Cline

###########################################################
#
# pfolder -- plots phase-folded versions of reduce log data
#
###########################################################


def pfolder(args=None):
    """``pfolder log [plotfile (dpi) width height] ccd aper``

    Folds data from reduce logs on user specified ephemeris (in MJD)
    and plots the results. Rather specific routine to help with timing
    tests where the LED switches on on the second and off on the half second.

    Parameters:

      log     : string
          name of reduce log file (text file with loads of columns)

      plotfile : string [hidden, defaults to 'none']
         File to save the plot to, e.g. 'plot.pdf' or 'plot.png' (the
         format is set by the extension), or 'none' to display it
         interactively.

      dpi : int [hidden, if plotfile is not 'none']
         dots per inch for the saved plot. Matters for bitmap formats such
         as png.

      width   : float [hidden]
         plot width (inches). Set = 0 to let the program choose.

      height  : float [hidden]
         plot height (inches). Set = 0 to let the program choose. BOTH
         width AND height must be non-zero to have any effect

      ccd     : string
         the CCD to consider, e.g. '1'

      aper    : string
         the aperture to consider

      t0      : float
         zero point of the ephemeris in MJD (i.e. no light travel correction)

      period  : float
         period to fold on [seconds]

    """

    command, args = cline.script_args(args)

    # get input section
    with Cline("HIPERCAM_ENV", ".hipercam", command, args) as cl:

        # register parameters
        cl.register("log", Cline.LOCAL, Cline.PROMPT)
        cl.register("plotfile", Cline.LOCAL, Cline.HIDE)
        cl.register("dpi", Cline.LOCAL, Cline.HIDE)
        cl.register("width", Cline.LOCAL, Cline.HIDE)
        cl.register("height", Cline.LOCAL, Cline.HIDE)
        cl.register("ccd", Cline.LOCAL, Cline.PROMPT)
        cl.register("aper", Cline.LOCAL, Cline.PROMPT)
        cl.register("t0", Cline.LOCAL, Cline.PROMPT)
        cl.register("period", Cline.LOCAL, Cline.PROMPT)

        # get inputs
        log = cl.get_value(
            "log", "reduce log file to plot", cline.Fname("hcam", hcam.LOG)
        )

        cl.warn_obsolete("device", "Use plotfile=<file> to save the plot.")
        cl.set_default("plotfile", "none")
        plotfile = cl.get_value(
            "plotfile", "file to save plot to ['none' to display it]", "none",
            ignore="none",
        )
        dpi = None
        if plotfile is not None:
            dpi = cl.get_value("dpi", "dots per inch", 240, 10)
        width = cl.get_value("width", "plot width (inches)", 0.0)
        height = cl.get_value("height", "plot height (inches)", 0.0)

        ccd = cl.get_value("ccd", "first CCD to plot", "1")
        aper = cl.get_value("aper", "first aperture", "1")
        t0 = cl.get_value("t0", "zero point of ephemeris [MJD]", 55000.0)
        period = cl.get_value("period", "period of ephemeris [seconds]", 1.0, 1e-6)

    # load the reduce log
    hlog = hcam.hlog.Hlog.fromLog(log)

    # start plot
    fig = plt.figure()
    if width > 0 and height > 0:
        fig.set_size_inches(width, height)
    ax = fig.add_subplot(1, 1, 1)

    # load counts data, fold, plot two cycles
    data = hlog.tseries(ccd, aper, "counts")
    data.t = np.mod(86400.0 * (data.t - t0) / period, 1)
    data.mplot(ax, mask=hcam.ALL_OK)
    data.t += 1
    data.mplot(ax, mask=hcam.ALL_OK)

    ax.set_xlabel("Phase [cycles]")
    ax.set_ylabel("Counts")
    ax.set_title("{:s}, CCD {:s}, Aperture {:s}".format(log, ccd, aper))

    mpl.show_or_save(fig, plotfile, dpi=dpi)
