import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from trm import cline

import hipercam as hcam
from hipercam.plotting import mpl
from hipercam.cline import Cline

##########################################
#
# plog -- simple plots of reduce log files
#
##########################################


def plog(args=None):
    """``plog log [plotfile (dpi) width height] ccd1 aper1 param1 ccd2 (aper2 param2
    scheme) [title]``

    Provides quick-look plots of HiPERCAM |reduce| logs.

    Parameters:

      log : string
          name of |reduce| ASCII log file (text file with loads of columns)

      plotfile : string [hidden, defaults to 'none']
         File to save the plot to, e.g. 'plot.pdf' or 'plot.png' (the
         format is set by the extension), or 'none' to display it
         interactively.

      dpi : int [hidden, if plotfile is not 'none']
         dots per inch for the saved plot. Matters for bitmap formats such
         as png.

      width : float [hidden]
         plot width (inches). Set = 0 to let the program choose.

      height : float [hidden]
         plot height (inches). Set = 0 to let the program choose. BOTH
         width AND height must be non-zero to have any effect

      ccd1 : str
         first CCD to consider, e.g. '1'

      aper1 : str
         first aperture to consider

      param1 : str
         first parameter to consider. Choices are 'x' = X position,
         'y' = Y position, 'f' = FWHM, 'b' = Moffat beta, 's' = sky,
         'm' = maximum counts in aperture

      ccd2 : str
         second CCD to consider; '!' to ignore. Can be (and typically
         would be) the same as ccd1.

      aper2 : str [if ccd2 != '!']
         second aperture to consider

      param2 : str [if ccd2 != '!']
         second parameter. See param1 for choices

      scheme : str [if ccd2 != '!']
         how to plot if both apertures are chosen. Choices:

            | 'd' = difference, i.e. plot 1-2
            | 'b' = both plotted on same panel
            | 'r' = ratio, i.e. 1 / 2, good for relative photom
            | 's' = scatter plot, 2 vs 1.

      title : str [hidden]
         plot title. Defaults to the run number if not specified

      badtime : bool [hidden]
         plot points marked as bad time in the log file. Default False.

    .. Note::

       Points marked bad, or flagged as having bad times or junk are
       ignored. i.e.  bitmask = BAD_TIME | JUNK is passed to every
       invocation of Tseries.mplot.  Be careful with linked apertures
       where all x, y, FWHM, beta automatically have negative errors
       since they are not fitted. See |flagcloud| for how to flag up
       junk data.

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
        cl.register("ccd1", Cline.LOCAL, Cline.PROMPT)
        cl.register("aper1", Cline.LOCAL, Cline.PROMPT)
        cl.register("param1", Cline.LOCAL, Cline.PROMPT)
        cl.register("ccd2", Cline.LOCAL, Cline.PROMPT)
        cl.register("aper2", Cline.LOCAL, Cline.PROMPT)
        cl.register("param2", Cline.LOCAL, Cline.PROMPT)
        cl.register("scheme", Cline.LOCAL, Cline.PROMPT)
        cl.register("title", Cline.LOCAL, Cline.HIDE)
        cl.register("badtime", Cline.LOCAL, Cline.HIDE)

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

        ccd1 = cl.get_value("ccd1", "first CCD to plot", "1")
        aper1 = cl.get_value("aper1", "first aperture", "1")
        param1 = cl.get_value(
            "param1",
            "first parameter [x, y, f(whm), b(eta), c(ounts), s(ky), m(ax)]",
            "c",
            lvals=("x", "y", "f", "b", "c", "s", "m"),
        )
        lab1 = "[CCD={:s},ap={:s},p={:s}]".format(ccd1, aper1, param1)

        ccd2 = cl.get_value("ccd2", "second CCD to plot ['!' to ignore]", ccd1)
        if ccd2 != "!":
            aper2 = cl.get_value("aper2", "second aperture", "1")
            param2 = cl.get_value(
                "param2",
                "second parameter [x, y, f(whm), b(eta), c(ounts), s(ky)]",
                "c",
                lvals=("x", "y", "f", "b", "c", "s"),
            )
            lab2 = "[CCD={:s},ap={:s},p={:s}]".format(ccd2, aper2, param2)

        # map to names used in reduce log files
        MAP = {
            "x": "x", "y": "y", "f": "fwhm", "b": "beta",
            "c": "counts", "s": "sky", "m" : "cmax"
        }
        pname1 = MAP[param1]
        if ccd2 != "!":
            pname2 = MAP[param2]
            scheme = cl.get_value(
                "scheme",
                "b(oth), d(ifference), r(atio), s(catter)",
                "b",
                lvals=("b", "d", "r", "s"),
            )

        cl.set_default("title", log)
        title = cl.get_value("title", "plot title", "Plot Title")
        badtime = cl.get_value("badtime", "plot points marked as bad time?", False)

    # load the reduce log
    hlog = hcam.hlog.Hlog.rascii(log)

    # start plot
    fig = plt.figure()
    if width > 0 and height > 0:
        fig.set_size_inches(width, height)
    ax = fig.add_subplot(1, 1, 1)

    dat1 = hlog.tseries(ccd1, aper1, pname1)

    # bitmask for points to ignore
    bitmask = hcam.JUNK
    if not badtime:
        bitmask |= hcam.BAD_TIME

    if ccd2 == "!":
        # just one
        dat1.mplot(ax, bitmask=bitmask)
        ax.set_xlabel("Time [MJD]")
        ax.set_ylabel(lab1)

    else:
        # two apertures
        dat2 = hlog.tseries(ccd2, aper2, pname2)
        if scheme == "b":
            # plot both together
            dat1.mplot(ax, "b", bitmask=bitmask)
            dat2.mplot(ax, "r", bitmask=bitmask)
            ax.set_xlabel("Time [MJD]")
            ax.set_ylabel(f"{lab1} & {lab2}")

        elif scheme == "r":
            # ratio
            ratio = dat1 / dat2
            ratio.mplot(ax, "b", bitmask=bitmask)
            ax.set_xlabel("Time [MJD]")
            ax.set_ylabel(f"{lab1} / {lab2}")

        elif scheme == "d":
            # difference
            diff = dat1 - dat2
            diff.mplot(ax, "b", bitmask=bitmask)
            ax.set_xlabel("Time [MJD]")
            ax.set_ylabel(f"{lab1} - {lab2}")

        elif scheme == "s":
            # scatter plot
            mask1 = dat1.get_mask(bitmask=bitmask, invert=True)
            mask2 = dat1.get_mask(bitmask=bitmask, invert=True)
            ok = ~mask1 & ~mask2
            ax.errorbar(
                dat1.y[ok], dat2.y[ok], dat2.ye[ok], dat1.ye[ok], ".", capsize=0
            )
            ax.set_xlabel(lab1)
            ax.set_ylabel(lab2)

    ax.set_title(title)

    mpl.show_or_save(fig, plotfile, dpi=dpi)
