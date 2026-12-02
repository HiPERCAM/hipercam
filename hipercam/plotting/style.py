"""
Backend-neutral look and feel.

Colours are given as indices into :data:`hipercam.core.CIS` (the PGPLOT
style colour table that hipercam has always used) or as (r,g,b) tuples
with components from 0 to 1, sizes in PGPLOT
"character height" units (1.0 is about 1/40 of the height of the plot
panel), and line widths in PGPLOT units of 0.005 inch. Each backend
translates these into its own units, so that all backends share a single
definition of the hipercam look.

Font sizes can be scaled globally with the environment variable
``HIPERCAM_PLOT_FSCALE`` (default 1).
"""

import os
from enum import IntEnum

from ..core import CIS, CNAMS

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
    # fringe pairs: line colour and width, end-point colour and size
    "fringe.line.ci": 2,
    "fringe.lw": 10,
    "fringe.end.ci": 4,
    "fringe.end.ch": 1.2,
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
    """Converts a colour (CIS index, colour name from core.CNAMS, or an (r,g,b)
    tuple with components in [0,1]) into an (r,g,b) tuple."""
    if isinstance(colour, str):
        return CIS[CNAMS[colour]]
    if isinstance(colour, (tuple, list)):
        return tuple(colour)
    return CIS[int(colour)]
