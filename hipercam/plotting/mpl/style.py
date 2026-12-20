# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Colours and the look-and-feel table (:data:`Params`) of the matplotlib plots.
"""

import os
import warnings

import matplotlib.colors as mcolors

# The named colours used by the old PGPLOT-based plotting, kept so that
# existing plots files look the same. These take precedence over any
# matplotlib colours of the same name (e.g. 'red', 'darkred').
PGPLOT_COLOURS = {
    "white": (1, 1, 1),
    "black": (0, 0, 0),
    "red": (0.898, 0, 0),
    "green": (0.082, 0.690, 0.102),
    "blue": (0.012, 0.263, 0.875),
    "pink": (1, 0.008, 0.553),
    "purple": (0.494, 0.118, 0.612),
    "turquoise": (0.024, 0.60, 0.675),
    "orange": (0.976, 0.451, 0.024),
    "mustard": (0.808, 0.702, 0.004),
    "magenta": (0.761, 0.0, 0.471),
    "mauve": (0.682, 0.443, 0.505),
    "vomit": (0.635, 0.643, 0.082),
    "darkred": (0.7, 0.008, 0.0),
    "mud": (0.498, 0.372, 0),
    "yellow": (0.95, 0.95, 0),
}


def rgb(cname):
    """Returns the RGB tuple for the colour 'cname'.

    'cname' can be one of the names in PGPLOT_COLOURS, which take precedence,
    or any colour that matplotlib understands, e.g. 'tab:blue' or '#ff8800'.

    Raises a ValueError if cname is not recognised.
    """
    if cname in PGPLOT_COLOURS:
        return PGPLOT_COLOURS[cname]
    try:
        return mcolors.to_rgb(cname)
    except ValueError:
        raise ValueError(f"colour = {cname} not recognised") from None


def ctrans(cname):
    """Checks a colour name read from a reduce file.

    Returns None if cname is '!' (meaning no colour), cname itself if it is
    a valid colour (see `rgb`), and otherwise warns and returns 'black'.
    """
    if cname == "!":
        return None
    if cname in PGPLOT_COLOURS or mcolors.is_color_like(cname):
        return cname

    warnings.warn(
        f"Failed to recognize colour = '{cname}'; defaulting to black.\n"
        f"Recognised colours are {', '.join(sorted(PGPLOT_COLOURS))},"
        " or any named matplotlib colour (e.g. 'tab:blue').\n"
    )
    return "black"


# Font scale factor
SCALE_FACTOR = float(os.environ.get("HIPERCAM_MPL_FSCALE", "1.0"))


# some look-and-feel globals.
Params = {
    # axis label fontsize
    "axis.label.fs": 14 * SCALE_FACTOR,
    # axis label colour
    "axis.label.col": PGPLOT_COLOURS["red"],
    # axis number fontsize
    "axis.number.fs": 14 * SCALE_FACTOR,
    # axis colour
    "axis.col": PGPLOT_COLOURS["blue"],
    # window box colour
    "ccd.box.col": PGPLOT_COLOURS["black"],
    # window label font size
    "win.label.fs": 12 * SCALE_FACTOR,
    # window label colour
    "win.label.col": PGPLOT_COLOURS["pink"],
    # window box colour
    "win.box.col": PGPLOT_COLOURS["turquoise"],
    # aperture target colour
    "aper.target.col": PGPLOT_COLOURS["black"],
    # aperture reference target colour
    "aper.reference.col": PGPLOT_COLOURS["green"],
    # aperture sky colour
    "aper.sky.col": PGPLOT_COLOURS["red"],
    # aperture label colour
    "aper.label.col": PGPLOT_COLOURS["blue"],
    # aperture link colour
    "aper.link.col": PGPLOT_COLOURS["pink"],
    # aperture mask colour
    "aper.mask.col": PGPLOT_COLOURS["pink"],
    # aperture extra colour
    "aper.extra.col": PGPLOT_COLOURS["black"],
    # moderate defect colour
    "defect.moderate.col": PGPLOT_COLOURS["orange"],
    # severe defect colour
    "defect.severe.col": PGPLOT_COLOURS["red"],
    # setup window box colour
    "setup.box.col": (0.8, 0.0, 0.0),
}
