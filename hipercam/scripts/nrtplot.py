import warnings

from trm import cline
from hipercam.scripts.rtplot import rtplot

__all__ = [
    "nrtplot",
]

#: nrtplot parameters that rtplot does not have: nxf (never used)
DROPPED = ("nxf",)


def nrtplot(args=None):
    """``nrtplot ...``

    Deprecated: use |rtplot|, which now has all of nrtplot's features
    (dark and fringe correction, colour maps, profile fits of targets in
    any CCD with a history of their FWHMs, one-off profile fits with the
    space bar, the angle between two targets) and runs it.

    nrtplot runs rtplot with the arguments given, ignoring 'nxf', which
    nrtplot never used. Parameter defaults are those of rtplot.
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
        name, eq, _ = arg.partition("=")
        if eq:
            if name in DROPPED:
                continue
        new.append(arg)

    return rtplot(["rtplot"] + new)
