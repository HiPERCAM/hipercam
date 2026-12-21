"""
Drawing primitives.

Overlays (apertures, defects, search boxes, fit markers ...) are expressed
as lists of these simple, picklable records in world (pixel) coordinates.
Backends only need to know how to draw these, and the records can be sent
to a separate plot-server process unchanged.

Colours are names or (r,g,b) tuples; sizes and line widths are in points
(see :mod:`hipercam.plotting.style`).
"""

from typing import NamedTuple, Any

import numpy as np

from .style import LineStyle, Symbol

__all__ = ("Polyline", "Circle", "Arrow", "Markers", "Text", "rect")


class Polyline(NamedTuple):
    x: Any  # array of x values
    y: Any  # array of y values
    col: Any = "black"
    lw: float = 1
    ls: LineStyle = LineStyle.SOLID


class Circle(NamedTuple):
    x: float
    y: float
    r: float
    col: Any = "black"
    lw: float = 1
    ls: LineStyle = LineStyle.SOLID


class Arrow(NamedTuple):
    x1: float
    y1: float
    x2: float
    y2: float
    col: Any = "black"
    lw: float = 1


class Markers(NamedTuple):
    x: Any  # array
    y: Any  # array
    symbol: Symbol = Symbol.FILLED_CIRCLE
    ms: float = 5.0  # width, points
    col: Any = "black"


class Text(NamedTuple):
    """Text at (x,y), font size 'fs' points. 'fjust' is the horizontal
    justification as in PGPLOT's pgptxt: 0 => (x,y) at the left of the
    string, 0.5 centre, 1 right; values beyond 1 shift the text further
    left. 'y' is the baseline. 'box' puts it on a translucent box (colour
    and opacity from the style's 'text.box' parameters), so that it reads
    over an image."""

    x: float
    y: float
    text: str
    col: Any = "black"
    fs: float = 10.0
    angle: float = 0.0
    fjust: float = 0.0
    bold: bool = False
    box: bool = False


def rect(xlo, xhi, ylo, yhi, col="black", lw=1, ls=LineStyle.SOLID):
    """Rectangle outline as a closed Polyline."""
    return Polyline(
        np.array([xlo, xhi, xhi, xlo, xlo], dtype=float),
        np.array([ylo, ylo, yhi, yhi, ylo], dtype=float),
        col,
        lw,
        ls,
    )

