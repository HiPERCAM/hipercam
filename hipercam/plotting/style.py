"""
Backend-neutral look and feel.

Colours are given as indices into :data:`_CIS` (the PGPLOT style colour
table that hipercam has always used), as names, or as (r,g,b) tuples. Sizes
are in PGPLOT
"character height" units (1.0 is about 1/40 of the height of the plot
panel), and line widths in PGPLOT units of 0.005 inch. Each backend
translates these into its own units, so that all backends share a single
definition of the hipercam look.

Font sizes can be scaled globally with the environment variable
``HIPERCAM_PLOT_FSCALE`` (default 1).
"""

import os
from enum import IntEnum


# The PGPLOT-style colour table, indexed by the colour numbers in Params.
# Private: stage 3 of the plotting merge replaces colour numbers with names.
_CIS = (
    (1, 1, 1),  # 0 -- white
    (0, 0, 0),  # 1 -- black
    (0.898, 0, 0),  # 2 -- red
    (0.082, 0.690, 0.102),  # 3 -- green
    (0.012, 0.263, 0.875),  # 4 -- blue
    (1, 0.008, 0.553),  # 5 -- pink
    (0.494, 0.118, 0.612),  # 6 -- purple
    (0.024, 0.60, 0.675),  # 7 -- turquoise
    (0.976, 0.451, 0.024),  # 8 -- orange
    (0.808, 0.702, 0.004),  # 9 -- mustard
    (0.761, 0.0, 0.471),  # 10 -- magenta
    (0.682, 0.443, 0.505),  # 11 -- mauve
    (0.635, 0.643, 0.082),  # 12 -- vomit
    (0.7, 0.008, 0.0),  # 13 -- darkred
    (0.498, 0.372, 0),  # 14 -- mud
    (0.95, 0.95, 0),  # 15 -- yellow
)

# Names of the colours in _CIS
_CNAMS = {
    "white": 0,
    "black": 1,
    "red": 2,
    "green": 3,
    "blue": 4,
    "pink": 5,
    "purple": 6,
    "turquoise": 7,
    "orange": 8,
    "mustard": 9,
    "magenta": 10,
    "mauve": 11,
    "vomit": 12,
    "darkred": 13,
    "mud": 14,
    "yellow": 15,
}

__all__ = ("Params", "Symbol", "LineStyle", "rgb", "FSCALE")

FSCALE = float(os.environ.get("HIPERCAM_PLOT_FSCALE", 1.0))

Params = {
    # axis label character height
    "axis.label.ch": 1.2,
    # axis label colour
    "axis.label.ci": 2,
    # axis number character height
    "axis.number.ch": 1.0,
    # axis colour index
    "axis.ci": 4,
    # CCD outline colour index
    "ccd.box.ci": 7,
    # window label character height
    "win.label.ch": 1.2,
    # window label colour index
    "win.label.ci": 5,
    # window box colour index
    "win.box.ci": 7,
    # aperture target colour
    "aper.target.ci": 1,
    # aperture reference target colour
    "aper.reference.ci": 3,
    # aperture sky colour
    "aper.sky.ci": 2,
    # aperture label colour
    "aper.label.ci": 4,
    # aperture link colour
    "aper.link.ci": 5,
    # aperture mask colour
    "aper.mask.ci": 5,
    # aperture extra colour
    "aper.extra.ci": 1,
    # moderate defect colour
    "defect.moderate.ci": 8,
    # severe defect colour
    "defect.severe.ci": 2,
    # aperture line width
    "aper.lw": 5,
    # aperture label character height
    "aper.label.ch": 1.0,
    # defect marker sizes
    "defect.point.moderate.ch": 1.3,
    "defect.point.severe.ch": 1.7,
    # hot pixel label sizes
    "defect.hot.moderate.ch": 1.0,
    "defect.hot.severe.ch": 1.1,
    # light curve symbol size
    "lc.symbol.ch": 0.5,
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
    """Converts a colour into an (r,g,b) tuple with components in [0,1].

    The colour can be an index into _CIS, a name (one of _CNAMS, which take
    precedence, or any colour matplotlib knows, as colours in reduce files
    can be), or an (r,g,b) tuple.
    """
    if isinstance(colour, str):
        if colour in _CNAMS:
            return _CIS[_CNAMS[colour]]
        # only matplotlib.colors, which doesn't import pyplot
        from matplotlib.colors import to_rgb

        return to_rgb(colour)
    if isinstance(colour, (tuple, list)):
        return tuple(colour)
    return _CIS[int(colour)]
