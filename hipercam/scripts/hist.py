import matplotlib.pyplot as plt
import numpy as np
from trm import cline

import hipercam as hcam
from hipercam.plotting import mpl
from hipercam.plotting.style import Params
from hipercam.cline import Cline

__all__ = [
    "hist",
]

##########################################
#
# hist -- plots histograms of MCCD objects
#
##########################################


def hist(args=None):
    """``hist ccd window x1 x2 nbins gplot (nx) msub (nint) [plotfile (dpi) width
    height]``

    Plots histograms of :class:`MCCD` objects. Histograms can be powerful
    diagnostics of CCD problems.

    Parameters:

      input : str
         name of the MCCD file

      ccd : str
         CCD or CCDs to plot in histogram form, one CCD per panel. Can be '0'
         for all of them or a specific set '2 3 5'

      window : str
         the window label to show. '0' will merge all windows on each CCD.

      x1 : float
         lower end of histogram range

      x2 : float
         upper end of histoigram range. Set == x1 to get automatic min to max.

      nbins : int
         number of bins to use for the histogram

      ymax : float
         maximum y value for plot; 0 for automatic

      gplot : bool
         plot a gaussian of the same mean and RMS as the data. Note
         this is not a fit.

      nx : int
         number of panels across to display, prompted if more than one CCD is
         to be plotted.

      msub : bool
         True/False to subtract median from each window before scaling

      nint : bool [if msub]
         True/False to take the nearest integer of the median or not. Can help
         with histograms of digitised data.

      plotfile : str [hidden, defaults to 'none']
         File to save the plot to, e.g. 'plot.pdf' or 'plot.png' (the format
         is set by the extension), or 'none' to display it interactively.

      dpi : int [hidden, if plotfile is not 'none']
         dots per inch for the saved plot. Matters for bitmap formats such
         as png.

      width : float [hidden]
         plot width (inches). Set = 0 to let the program choose.

      height : float [hidden]
         plot height (inches). Set = 0 to let the program choose.
         BOTH width AND height must be non-zero to have any effect

    """

    command, args = cline.script_args(args)

    # get input section
    with Cline("HIPERCAM_ENV", ".hipercam", command, args) as cl:

        # register parameters
        cl.register("input", Cline.LOCAL, Cline.PROMPT)
        cl.register("ccd", Cline.LOCAL, Cline.PROMPT)
        cl.register("window", Cline.LOCAL, Cline.PROMPT)
        cl.register("x1", Cline.LOCAL, Cline.PROMPT)
        cl.register("x2", Cline.LOCAL, Cline.PROMPT)
        cl.register("nbins", Cline.LOCAL, Cline.PROMPT)
        cl.register("ymax", Cline.LOCAL, Cline.PROMPT)
        cl.register("gplot", Cline.LOCAL, Cline.PROMPT)
        cl.register("nx", Cline.LOCAL, Cline.PROMPT)
        cl.register("msub", Cline.GLOBAL, Cline.PROMPT)
        cl.register("nint", Cline.GLOBAL, Cline.PROMPT)
        cl.register("plotfile", Cline.LOCAL, Cline.HIDE)
        cl.register("dpi", Cline.LOCAL, Cline.HIDE)
        cl.register("width", Cline.LOCAL, Cline.HIDE)
        cl.register("height", Cline.LOCAL, Cline.HIDE)

        # get inputs
        frame = cl.get_value(
            "input", "frame to plot", cline.Fname("hcam", hcam.HCAM)
        )
        mccd = hcam.MCCD.read(frame)

        # define the panel grid
        nxdef = cl.get_default("nx", 3)

        max_ccd = len(mccd)
        if max_ccd > 1:
            ccd = cl.get_value("ccd", "CCD(s) to plot [0 for all]", "0")
            if ccd == "0":
                ccds = list(mccd.keys())
            else:
                ccds = ccd.split()
        else:
            ccds = list(mccd.keys())

        wnam = cl.get_value("window", "window to plot [0 for all]", "0")

        x1 = cl.get_value("x1", "left-hand value of histogram", 0.0)
        x2 = cl.get_value("x2", "right-hand value of histogram", 0.0)
        if x1 != x2:
            range = (x1, x2)
        else:
            range = None
        nbins = cl.get_value(
            "nbins", "number of bins for the histogram", 100, 2
        )
        ymax = cl.get_value(
            "ymax", "maximum Y value for plots [0 for automatic]", 0., 0.
        )
        gplot = cl.get_value("gplot", "overplot gaussians?", True)

        if len(ccds) > 1:
            nxdef = min(len(ccds), nxdef)
            cl.set_default("nx", nxdef)
            nx = cl.get_value("nx", "number of panels in X", 3, 1)
        else:
            nx = 1

        msub = cl.get_value("msub", "subtract median from each window?", True)
        if msub:
            nint = cl.get_value("nint", "take nearest integer median?", True)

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

    nccd = len(ccds)
    ny = nccd // nx if nccd % nx == 0 else nccd // nx + 1

    # start plot
    fig, axs = plt.subplots(ny, nx, sharex=True, squeeze=False)
    if width > 0 and height > 0:
        fig.set_size_inches(width, height)

    for n, (cnam,ax) in enumerate(zip(ccds,axs.flat)):
        ccd = mccd[cnam]

        if msub:
            # subtract median from each window
            for wind in ccd.values():
                wmed = wind.median()
                if nint:
                    wmed = round(wmed)
                wind -= wmed

        if wnam == "0":
            arr = ccd.flatten()
        else:
            arr = ccd[wnam].flatten()

        n, bins, ps = ax.hist(arr, bins=nbins, range=range)

        num = len(arr)
        mean = arr.mean()
        std = arr.std()
        if wnam == "0":
            ax.set_title("CCD = {:s}, σ = {:.2f}".format(cnam, std))
        else:
            ax.set_title(
                "CCD = {:s}, window = {:s}, σ = {:.2f}".format(cnam, wnam, std)
            )

        if gplot:
            x1, x2 = bins.min(), bins.max()
            x = np.linspace(x1, x2, 500)
            y = (
                abs(x2 - x1)
                / nbins
                * num
                * np.exp(-(((x - mean) / std) ** 2) / 2.0)
                / np.sqrt(2.0 * np.pi)
                / std
            )
            ax.plot(x, y, "r--", lw=0.5)

        if ymax > 0.:
            ax.set_ylim(0,ymax)
        ax.set_ylabel("Number of pixels")
        ax.set_xlabel("Counts")
        ax.tick_params(labelsize=Params["axis.number.fs"])

    plt.tight_layout()
    mpl.show_or_save(fig, plotfile, dpi=dpi)
