"""
Window memory: commands store the size and position of their plot windows
as their own parameter defaults, so that the next run opens its windows in
the same places, on any backend.

A window's geometry is (width, height, xpos, ypos): width and height in
inches, the position of its top-left corner in screen pixels (as matplotlib's
windows report it), positions None where unknown or to be left to
the window manager.
"""

from ..cline import Cline, ClineError

__all__ = ("window_geometry", "store_geometry", "remember")


def window_geometry(width, height, xpos, ypos):
    """The geometry to open a window with, from a command's parameters
    (prefix 'width', 'height', 'xpos', 'ypos'): positions of 0, 0 (the
    parameters' default) leave the window's position to the window
    manager."""
    if xpos == 0 and ypos == 0:
        xpos = ypos = None
    return (width, height, xpos, ypos)


def store_geometry(command, args, prefix, geometry):
    """Stores a window's geometry as the defaults of a command's parameters
    '<prefix>width', '<prefix>height', '<prefix>xpos' and '<prefix>ypos', for
    the command's next run. Positions of None leave the stored ones as they
    are.

    Arguments::

        command : str
            the command, as passed to Cline (its name)

        args : list[str]
            the command's arguments (see `trm.cline.script_args()`)

        prefix : str
            the parameters' prefix, e.g. 'im' for 'imwidth', ...

        geometry : tuple
            (width, height, xpos, ypos) of the window

    Returns the geometry stored, with the positions as stored.
    """
    width, height, xpos, ypos = geometry
    with Cline("HIPERCAM_ENV", ".hipercam", command, args) as cl:
        for name in ("width", "height", "xpos", "ypos"):
            cl.register(prefix + name, Cline.LOCAL, Cline.HIDE)
        cl.set_default(prefix + "width", float(width))
        cl.set_default(prefix + "height", float(height))
        if xpos is not None and ypos is not None:
            xpos, ypos = int(xpos), int(ypos)
            cl.set_default(prefix + "xpos", xpos)
            cl.set_default(prefix + "ypos", ypos)
        else:
            # position unknown (e.g. PGPLOT): keep what was stored
            try:
                xpos = cl.retrieve_value(prefix + "xpos")
                ypos = cl.retrieve_value(prefix + "ypos")
            except ClineError:
                xpos, ypos = 0, 0
    return width, height, xpos, ypos


def remember(figures, command, args):
    """Stores the geometry of each of a command's windows that can report
    it, and says so. 'figures' maps each window's parameter prefix to its
    :class:`~hipercam.plotting.Figure`."""
    for prefix, fig in figures.items():
        geometry = fig.geometry()
        if geometry is None:
            continue
        width, height, xpos, ypos = store_geometry(command, args, prefix, geometry)
        print(
            "Window geometry stored for next time [memory=yes]:"
            f" {prefix}width={width:.1f}, {prefix}height={height:.1f},"
            f" {prefix}xpos={xpos}, {prefix}ypos={ypos}"
        )
