"""
Drawing primitives.

Overlays (apertures, defects, search boxes, fit markers ...) are expressed
as lists of these simple, picklable records in world (pixel) coordinates.
Backends only need to know how to draw these, and the records can be sent
to a separate plot-server process unchanged.

Colours, sizes and line widths follow the conventions of
:mod:`hipercam.plotting.style`.
"""

from typing import NamedTuple, Any

import numpy as np

__all__ = ("Polyline", "Circle", "Arrow", "Markers", "Text", "rect")


class Polyline(NamedTuple):
    x: Any  # array of x values
    y: Any  # array of y values
    ci: Any = 1
    lw: float = 1
    ls: int = 1


class Circle(NamedTuple):
    x: float
    y: float
    r: float
    ci: Any = 1
    lw: float = 1
    ls: int = 1


class Arrow(NamedTuple):
    x1: float
    y1: float
    x2: float
    y2: float
    ci: Any = 1
    lw: float = 1


class Markers(NamedTuple):
    x: Any  # array
    y: Any  # array
    symbol: int = 17
    ch: float = 1.0
    ci: Any = 1


class Text(NamedTuple):
    """Text at (x,y). 'fjust' is the horizontal justification as in PGPLOT's
    pgptxt: 0 => (x,y) at the left of the string, 0.5 centre, 1 right; values
    beyond 1 shift the text further left. 'y' is the baseline."""

    x: float
    y: float
    text: str
    ci: Any = 1
    ch: float = 1.0
    angle: float = 0.0
    fjust: float = 0.0
    lw: float = 1


def rect(xlo, xhi, ylo, yhi, ci=1, lw=1, ls=1):
    """Rectangle outline as a closed Polyline."""
    return Polyline(
        np.array([xlo, xhi, xhi, xlo, xlo], dtype=float),
        np.array([ylo, ylo, yhi, yhi, ylo], dtype=float),
        ci,
        lw,
        ls,
    )

