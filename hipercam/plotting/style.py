"""
Backend-neutral look and feel, shared by every plotting backend.

Colours are names: those in :data:`COLOURS`, the colours hipercam has always
used, which take precedence, or any colour matplotlib knows (e.g.
'tab:blue', '#ff8800'). (r,g,b) tuples work too. :func:`rgb` turns any of
them into an (r,g,b) tuple.

The sizes ending '.ch' are in PGPLOT "character height" units (1.0 is about
1/40 of the height of the plot panel), and line widths in PGPLOT units of
0.005 inch; the font sizes ending '.fs' (used by the matplotlib plots) are
in points. Each backend translates these into its own units, so that all
backends share a single definition of the hipercam look.

Font sizes can be scaled globally with the environment variable
``HIPERCAM_PLOT_FSCALE`` (default 1); the '.fs' sizes with
``HIPERCAM_MPL_FSCALE``.
"""

import os
from enum import IntEnum

__all__ = ("COLOURS", "Params", "Symbol", "LineStyle", "rgb", "FSCALE")

#: The named colours of the old PGPLOT-based plotting, kept so that plots
#: look the same. They take precedence over any matplotlib colours of the
#: same name (e.g. 'red', 'darkred').
COLOURS = {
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

FSCALE = float(os.environ.get("HIPERCAM_PLOT_FSCALE", 1.0))

# font scale of the matplotlib plots
_MPL_FSCALE = float(os.environ.get("HIPERCAM_MPL_FSCALE", "1.0"))

Params = {
    # axis label font size, points
    "axis.label.fs": 14 * _MPL_FSCALE,
    # axis label character height
    "axis.label.ch": 1.2,
    # axis label colour
    "axis.label.col": "red",
    # axis number font size, points
    "axis.number.fs": 14 * _MPL_FSCALE,
    # axis number character height
    "axis.number.ch": 1.0,
    # axis colour
    "axis.col": "blue",
    # CCD outline colour
    "ccd.box.col": "black",
    # window label font size, points
    "win.label.fs": 12 * _MPL_FSCALE,
    # window label character height
    "win.label.ch": 1.2,
    # window label colour
    "win.label.col": "pink",
    # window box colour
    "win.box.col": "turquoise",
    # aperture target colour
    "aper.target.col": "black",
    # aperture reference target colour
    "aper.reference.col": "green",
    # aperture sky colour
    "aper.sky.col": "red",
    # aperture label colour
    "aper.label.col": "blue",
    # aperture link colour
    "aper.link.col": "pink",
    # aperture mask colour
    "aper.mask.col": "pink",
    # aperture extra colour
    "aper.extra.col": "black",
    # aperture line width
    "aper.lw": 5,
    # aperture label character height
    "aper.label.ch": 1.0,
    # moderate defect colour
    "defect.moderate.col": "orange",
    # severe defect colour
    "defect.severe.col": "red",
    # defect marker sizes
    "defect.point.moderate.ch": 1.3,
    "defect.point.severe.ch": 1.7,
    # hot pixel label sizes
    "defect.hot.moderate.ch": 1.0,
    "defect.hot.severe.ch": 1.1,
    # light curve symbol size
    "lc.symbol.ch": 0.5,
    # setup window box colour
    "setup.box.col": (0.8, 0.0, 0.0),
}


class Symbol(IntEnum):
    """Marker symbols, numbered as in PGPLOT."""

    DOT = 1
    PLUS = 2
    STAR = 3
    CIRCLE = 4
    CROSS = 5
    SQUARE = 6
    OPEN_TRIANGLE = 7
    FILLED_CIRCLE = 17


class LineStyle(IntEnum):
    """Line styles, numbered as in PGPLOT."""

    SOLID = 1
    DASHED = 2
    DOT_DASH = 3
    DOTTED = 4


def rgb(colour):
    """Returns the (r,g,b) tuple, components 0 to 1, of a colour: a name
    (one of :data:`COLOURS`, which take precedence, or any colour matplotlib
    understands, e.g. 'tab:blue' or '#ff8800'), or an (r,g,b) tuple.

    Raises a ValueError if the colour is not recognised.
    """
    if isinstance(colour, (tuple, list)):
        return tuple(colour)
    if colour in COLOURS:
        return COLOURS[colour]
    # only matplotlib.colors, which doesn't import pyplot
    from matplotlib.colors import to_rgb

    try:
        return to_rgb(colour)
    except ValueError:
        raise ValueError(f"colour = {colour!r} not recognised") from None
