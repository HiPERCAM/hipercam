# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
matplotlib figures: creating them, the multi-CCD frame of the static plotting
scripts, window positions and their memory, interactive set-up, and showing or
saving.
"""

from __future__ import annotations

import re
from typing import TYPE_CHECKING

import matplotlib as mpl
import matplotlib.pyplot as plt

from ...cline import Cline, ClineError
from ..scaling import intensity_limits
from .draw import plot_ccd, plot_ccd_defects

if TYPE_CHECKING:
    from ...ccd import MCCD
    from ...defect import CcdDefect


def get_window_position(fig):
    """Extracts the position of an open figure window.

    Returns [xpos, ypos] in screen pixels, or None if the backend is not one
    we know how to query (e.g. the macOS backend).
    """
    manager = fig.canvas.manager
    backend = plt.get_backend().lower()

    if "qt" in backend:
        # Qt uses QRect: x(), y()
        rect = manager.window.geometry()
        xpos, ypos = rect.x(), rect.y()
        return [xpos, ypos]

    elif "tk" in backend:
        # Tk returns a string formatted as 'WxH+X+Y', or '-X-Y' for negative positions
        geom = manager.window.geometry()
        match = re.match(r"(\d+)x(\d+)([+-]\d+)([+-]\d+)", geom)
        _width, _height, xpos, ypos = match.groups()
        return [int(xpos), int(ypos)]

    elif "wx" in backend:
        # wxPython uses tuples for position and size
        xpos, ypos = manager.frame.GetPosition()
        return [xpos, ypos]

    else:
        return None



def set_window_position(fig, xpos, ypos):
    """Sets the position of the figure window."""
    manager = fig.canvas.manager
    backend = plt.get_backend().lower()
    xpos = int(xpos)
    ypos = int(ypos)

    if "qt" in backend:
        rect = manager.window.geometry()
        manager.window.setGeometry(xpos, ypos, rect.width(), rect.height())
    elif "tk" in backend:
        xpos_str = f"-{-xpos}" if xpos < 0 else f"+{xpos}"
        ypos_str = f"-{-ypos}" if ypos < 0 else f"+{ypos}"
        manager.window.geometry(f"{xpos_str}{ypos_str}")
    elif "wx" in backend:
        width, height = manager.frame.GetSize()
        manager.frame.SetSize(xpos, ypos, width, height)



def store_window(fig, command, args, prefix="im"):
    """Store the figure size and position in the Cline file for a script.

    This is to replicate the PGPLOT behaviour of keeping the windows open
    after a script has finished. We can't do that without a long-lasting server,
    but this allows you to position the window and have it reopen in the same
    position when the script is restarted.

    Arguments::

        fig : matplotlib.figure.Figure
            The figure to store the size and position for.

        command : str
            The command to store the window size and position for.
            This is sent directly to Cline, so should be the name of the script
            that is calling this function.

        args : list[str]
            The arguments to the script command, which will be stored in the Cline file.
            See `trm.cline.script_args()` for details.

        prefix : str
            The prefix to use for the parameter names in the Cline file.
            Parameters will be stored as:
                {prefix}width, {prefix}height, {prefix}xpos, {prefix}ypos
            Default is "im", so the parameters will be:
                "imwidth", "imheight", "imxpos", "imypos"

    """
    with Cline("HIPERCAM_ENV", ".hipercam", command, args) as cl:
        # get config param names
        width_param = f"{prefix}width"
        height_param = f"{prefix}height"
        xpos_param = f"{prefix}xpos"
        ypos_param = f"{prefix}ypos"

        # get and store the current figure size (in inches)
        width = fig.get_figwidth()
        height = fig.get_figheight()
        cl.register(width_param, Cline.LOCAL, Cline.HIDE)
        cl.register(height_param, Cline.LOCAL, Cline.HIDE)
        cl.set_default(width_param, width)
        cl.set_default(height_param, height)

        # get and store the current screen position of the figure (in pixels)
        cl.register(xpos_param, Cline.LOCAL, Cline.HIDE)
        cl.register(ypos_param, Cline.LOCAL, Cline.HIDE)
        position = get_window_position(fig)
        if position is not None:
            xpos, ypos = position
            cl.set_default(xpos_param, xpos)
            cl.set_default(ypos_param, ypos)
        else:
            # can't read the position with this backend, so leave the
            # stored values unchanged (the size is still saved)
            try:
                xpos = cl.retrieve_value(xpos_param)
                ypos = cl.retrieve_value(ypos_param)
            except ClineError:
                xpos, ypos = 0, 0

    return width, height, xpos, ypos



def create_figure(
    cnams: list[str],
    ncols: int,
    region: tuple[int, int, int, int] | None = None,
    title: str | None = None,
    figsize: tuple[float, float] | None = None,
    position: tuple[int, int] | None = None,
):
    """
    Sets up the figure and axes for plotting an MCCD.

    This is separate from plot_frame because for an animation,
    the figure and axes are set up once and then reused.

    Arguments::

        cnams : list[str]
            The names of the CCDs to create axes for.

        ncols : int
            The number of columns in the grid of subplots

        region : tuple[int, int, int, int] | None
            The region to plot, values are (xmin, xmax, ymin, ymax)
            If None, the entire CCD is displayed.

        title : str
            The title of the figure, used for the window title.

        figsize : tuple[float, float] | None
            The width and height of the figure, in inches.
            If None, the default size is used.

        position : tuple[int, int] | None
            The position of the figure window on the screen, in pixels.
            If None, the default position is used.

    Returns::
        fig: matplotlib.figure.Figure
            The figure object.

        axs: dict[str, matplotlib.axes.Axes]
            A dictionary of the Axes objects, one per CCD, labeled by their names.
    """
    if region is None:
        region = [None, None, None, None]
    xlim = region[0:2]
    ylim = region[2:4]

    # Create the figure for the image plot
    fig = plt.figure()
    if title is not None:
        fig.canvas.manager.set_window_title(title)
    if figsize is not None and figsize[0] > 0 and figsize[1] > 0:
        fig.set_size_inches(figsize)
    if position is not None:
        set_window_position(fig, position[0], position[1])

    # Define the panel grid
    ncols = min(len(cnams), ncols) if len(cnams) > 1 else 1
    nrows = len(cnams) // ncols if len(cnams) % ncols == 0 else len(cnams) // ncols + 1

    # Create the axes
    axs = {}
    for n, cnam in enumerate(cnams):
        if n == 0:
            ax = first_ax = fig.add_subplot(nrows, ncols, n + 1)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlim(*xlim)
            ax.set_ylim(*ylim)
        else:
            # subsequent axes share the same x and y as the first
            ax = fig.add_subplot(
                nrows,
                ncols,
                n + 1,
                sharex=first_ax,
                sharey=first_ax,
            )
            ax.set_aspect("equal")

        # store the axes for each CCD in a dictionary for later reference
        axs[cnam] = ax

    return fig, axs



def plot_frame(
    mccd: MCCD,
    cnams: str | list[str] = "0",
    ncols: int = 3,
    defects: dict[str, CcdDefect] | None = None,
    msub: bool = False,
    cmap: str = "Greys",
    iset: str = "p",
    ilim: tuple[float, float] | None = None,
    region: tuple[int, int, int, int] | None = None,
    title: str | None = None,
    figsize: tuple[float, float] | None = None,
    position: tuple[int, int] | None = None,
) -> tuple[plt.Figure, dict[str, plt.Axes]]:
    """Creates a plot of an :class:`Mccd` object.

    Each CCD is added to a subplot in a grid.

    Arguments::

        mccd : :class:`MCCD`
            The MCCD to plot

        cnams : str | list[str]
            The name(s) of the CCDs to plot.
            If "0" then all CCDs in the MCCD are plotted.

        ncols : int
            The number of columns in the grid of subplots

        defects: dict[str, :class:`CcdDefect`] or None
            groups of defects to plot on each CCD
            keys should be cnams

        msub : bool
            Whether to subtract the median from each window before plotting

        cmap : str
            The name of the colormap to use for the images

        iset : str
            How to set the intensity scale for the images:
                'a' for automatic min/max range
                'd' for direct values (set using `ilim`)
                'p' for percentiles (set using `ilim`)
            See :func:`hipercam.plotting.scaling.intensity_limits`.

        ilim : tuple[float, float] | None
            Lower and upper limits for the intensity scaling:
                If iset='d' these are the lower and upper intensity limits
                If iset='p' these are the lower and upper percentiles
                If iset='a' this argument is ignored
            None for the defaults: (5, 95) percentiles, or 0 to 1000.

        region : tuple[int, int, int, int] | None
            The region to plot, values are (xmin, xmax, ymin, ymax)
            If None, the entire CCD is displayed.
            If iset='p', only this region is used to compute the percentiles for
            intensity scaling.

        title : str | None
            The title of the figure, used for the window title.

        figsize : tuple[float, float] | None
            The width and height of the figure, in inches.
            If None, the default size is used.

        position : tuple[int, int] | None
            The position of the figure window on the screen, in pixels.
            If None, the default position is used.

    Returns:
        fig : :class:`matplotlib.figure.Figure`
            The Figure object.

        axs : dict[str, :class:`matplotlib.axes.Axes`]
            A dictionary mapping CCD names to their corresponding Axes objects.

    """
    if cnams == "0" or len(mccd) == 1:
        cnams = list(mccd.keys())
    if isinstance(cnams, str):
        cnams = [cnams]

    # Create the figure and axes
    fig, axs = create_figure(
        cnams=cnams,
        ncols=ncols,
        region=region,
        title=title,
        figsize=figsize,
        position=position,
    )

    # Plot each CCD on its axes
    for cnam, ax in axs.items():
        # Subtract median from each window, if requested
        if msub:
            for wind in mccd[cnam].values():
                wind -= wind.median()

        # Get scale limits
        vmin, vmax = intensity_limits(mccd[cnam], iset, ilim, region)

        # Plot the ccd
        plot_ccd(
            ax,
            mccd[cnam],
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            tlabel=f"CCD {cnam}",
        )

        # Plot the defects, if any
        if defects is not None:
            plot_ccd_defects(ax, defects[cnam] if cnam in defects else None)

    # Adjust the layout to prevent overlap
    fig.tight_layout()

    return fig, axs



def setup_plot(fig, disable_shortcuts=True):
    """Set up the plot for interactive use.

    These are various tweaks to make interactive plotting more user-friendly.
    """
    backend = mpl.get_backend().lower()

    # Start the interactive plot in pan mode, if not using the Tk backend
    # (commit 11a9b65 added the skip "to help target selection when using TkAgg",
    #  not sure why or if it's still necessary?)
    # There also might not be a toolbar with non-interactive backends, or if the user
    # has set the 'toolbar' rcParam to 'None'.
    toolbar = fig.canvas.manager.toolbar
    if backend != "tkagg" and toolbar is not None:
        toolbar.pan()

    # Disable the default key shortcuts as we often use them for other things
    if disable_shortcuts:
        for key in [k for k in mpl.rcParams.keys() if k.startswith("keymap.")]:
            mpl.rcParams[key] = ""

    # Replace the default matplotlib cursors with a more precise pointer.
    from matplotlib.backend_bases import cursors

    if backend.startswith("qt"):
        from matplotlib.backends.backend_qt import cursord
    elif backend.startswith("gtk3"):
        from matplotlib.backends.backend_gtk3 import cursord
    else:
        return

    try:
        # Pan mode
        cursord[cursors.MOVE] = cursord[cursors.POINTER]
        # Zoom mode
        cursord[cursors.SELECT_REGION] = cursord[cursors.POINTER]
    except KeyError:
        pass



def show_or_save(fig, plotfile=None, **kwargs):
    """Display a figure interactively, or save it to a file.

    This used by scripts with a ``plotfile`` parameter.

    Arguments::

        fig : matplotlib.figure.Figure
            The figure to display or save.

        plotfile : str | None
            Name of the file to save the plot to, e.g. 'plot.pdf' or 'plot.png';
            the format is set by the extension. None to display the plot
            interactively instead.

        kwargs :
            Passed to :meth:`matplotlib.figure.Figure.savefig` when saving,
            e.g. ``dpi``.
    """
    if plotfile is None:
        plt.show()
    else:
        fig.savefig(plotfile, **kwargs)
        plt.close(fig)
        print(f"Plot written to {plotfile}")
