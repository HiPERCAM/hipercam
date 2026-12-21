import sys
import os

import numpy as np
import matplotlib.pyplot as plt

from trm import cline

import hipercam as hcam
from hipercam.plotting import mpl
from hipercam.cline import Cline

##########################################
#
# exploss -- computes exposure loss factor
#
##########################################


def exploss(args=None):
    """``exploss log [plotfile (dpi) width height] aper readout gain``

    Computes the equivalent exposure time needed to match the
    signal-to-noise ratio of the current input log file as a fraction
    of the actual exposure time, assuming one had an identical
    detector except it had zero readout noise. The purpose of the
    routine is to help in judging how readout noise limited a given
    run is. The result is a loss factor between 0 and 1. If close to
    1, readout noise is not significant. A value of 0.5 means that, in
    the absence of readout noise, you could have achieved the same
    signal-to-noise ratio in half the time you actually used. The
    point is one can tilt towards effectively zero readnoise case by
    exposing longer / reading out less often.

    As well as the loss factor for the supplied run (plotted in blue),
    the case for double the exposure time is plotted (in red). If this
    is significantly larger than the blue values, it may be advisable
    to increase the exposure time or add to NBLUE / NSKIP. Basically
    you want all curves to be close to the upper level of 1, or you
    are effectively throwing away time by reading out too often. Of
    course you may have little choice, and so it is important to
    consider what exposure time you really need.

    The key determinant as to whether readout noise matters is how
    the quantity n*gain*readout**2, where n = number of pixels in
    target aperture, compares with obj+n*sky, where obj is the total
    number of object counts in the aperture and sky in the sky
    background per pixel (both ADU). Thus readout noise tends to be of
    less significance during bright time, and seeing is important,
    particularly during dark time, since that is what determines "n".
    Always remember, in very bad seeing, binning might be an option.

    Arguments::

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
         plot height (inches). Set = 0 to let the program choose.
         BOTH width AND height must be non-zero to have any effect

      aper : str
         aperture to consider

      readout : float
         readout noise, RMS ADU.

      gain : float
         Gain,  electrons/ADU.

    .. Note::

       The results from this script are *meaningless* if the data
       were not bias-subtracted during |reduce|! You have been warned.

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
        cl.register("aper", Cline.LOCAL, Cline.PROMPT)
        cl.register("readout", Cline.LOCAL, Cline.PROMPT)
        cl.register("gain", Cline.LOCAL, Cline.PROMPT)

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
        aper = cl.get_value("aper", "aperture", "1")
        readout = cl.get_value("readout", "readout noise [ADU]", 2.5)
        gain  = cl.get_value("gain", "gain [electrons/ADU]", 1.0)

    # load the reduce log
    hlog = hcam.hlog.Hlog.rascii(log)

    ccds = []
    for ccd in hlog:
        if aper in hlog.apnames[ccd]:
            ccds.append(ccd)

    fig,axs = plt.subplots(len(ccds),1,sharex=True)
    if width > 0 and height > 0:
        fig.set_size_inches(width, height)

    bitmask = hcam.BAD_TIME|hcam.JUNK

    print()
    for ccd,ax in zip(ccds,axs):
        tims = hlog[ccd][f'MJD']
        obj = hlog[ccd][f'counts_{aper}']
        nsky = hlog[ccd][f'nsky_{aper}']
        sky = hlog[ccd][f'sky_{aper}']

        objsky = obj + nsky*sky
        lfac = objsky/(nsky*gain*readout**2 + objsky)
        lfac2 = 2*objsky/(nsky*gain*readout**2 + 2*objsky)
        ax.plot(tims,lfac,'.b')
        ax.plot(tims,lfac2,'.r')
        ax.set_title(f'CCD {ccd}')
        ax.set_ylabel('Loss factor')
        ax.axhline(1,ls='--',color='k')
        ax.set_ylim(0,1.1)
        print(f'Median loss factor of CCD {ccd} = {np.median(lfac):.3f}')

    ax.set_xlabel('Time [MJD]')

    print("""
The three strategies to combat read noise are:
 (1) increase the exposure time,
 (2) use of on-chip binning 2x2 etc,
 (2) increase NBLUE (ultracam) or NSKIP (hipercam).
    """)

    mpl.show_or_save(fig, plotfile, dpi=dpi)
