import warnings

from trm import cline

# Fpar used to live here (hplot imported it); kept importable from here
from hipercam.fitting import Fpar  # noqa: F401
from hipercam.scripts.rtplot import rtplot

__all__ = [
    "nrtplot",
]

#: nrtplot parameters with different names in rtplot
RENAMED = {"imwidth": "width", "imheight": "height"}

#: nrtplot parameters that rtplot does not need
DROPPED = ("tupdate", "memory", "nxf")


def nrtplot(args=None):
    """``nrtplot ...``

    Deprecated: use |rtplot|, which now has all of nrtplot's features
    (dark and fringe correction, colour maps, profile fits of targets in
    any CCD with a history of their FWHMs, one-off profile fits with the
    space bar, the angle between two targets) and runs it.

    nrtplot runs rtplot with the arguments given, renaming 'imwidth' and
    'imheight' to rtplot's 'width' and 'height' and ignoring 'tupdate' and
    'memory', which rtplot does not need. Parameter defaults are those of
    rtplot.
    """
    warnings.warn(
        "nrtplot is deprecated and will be removed; use rtplot, which now has all"
        " of nrtplot's features",
        FutureWarning,
        stacklevel=2,
    )
    command, args = cline.script_args(args)

    new = []
    for arg in args:
        name, eq, value = arg.partition("=")
        if eq:
            if name in DROPPED:
                continue
            arg = f"{RENAMED.get(name, name)}={value}"
        new.append(arg)

    return rtplot(["rtplot"] + new)
