"""
Drawing of :mod:`hipercam.plotting.primitives` with matplotlib, in the
shared hipercam style (:mod:`hipercam.plotting.style`).

Each primitive becomes one matplotlib artist, so that callers can keep the
artists to remove them later or, for blitted animation, to update them in
place (:func:`update`). Used by :mod:`hipercam.mpl`.

Units: style sizes in PGPLOT character heights are converted at
:data:`PT_PER_CH` points per unit (scaled by HIPERCAM_PLOT_FSCALE and the
older HIPERCAM_MPL_FSCALE); line widths in PGPLOT units of 0.005 inch at
0.36 points each (and at least :data:`MIN_LW`).
"""

import os

import numpy as np
from matplotlib.patches import Circle as _Circle
from matplotlib.transforms import offset_copy

from .primitives import Arrow, Circle, Markers, Polyline, Text
from .style import FSCALE, Params, Symbol, rgb

__all__ = ("draw", "update", "style_axes", "fontsize", "linewidth", "PT_PER_CH")

#: older font scaling variable, still honoured for matplotlib plots
MPL_FSCALE = float(os.environ.get("HIPERCAM_MPL_FSCALE", 1.0))

#: points per unit of PGPLOT character height
PT_PER_CH = 11.7 * FSCALE * MPL_FSCALE

#: points per PGPLOT line width unit (0.005 inch = 0.36 pt), and minimum width
PT_PER_LW = 0.36
MIN_LW = 0.8

#: marker size in points per unit of character height
MARKER_PT = 4.5

_LINESTYLES = {1: "-", 2: "--", 3: "-.", 4: ":", 5: (0, (3, 1, 1, 1, 1, 1))}

# PGPLOT marker number -> (matplotlib marker, filled)
_MARKERS = {
    int(Symbol.DOT): (".", True),
    int(Symbol.PLUS): ("+", True),
    int(Symbol.STAR): ("*", True),
    int(Symbol.CIRCLE): ("o", False),
    int(Symbol.CROSS): ("x", True),
    int(Symbol.SQUARE): ("s", False),
    int(Symbol.OPEN_TRIANGLE): ("^", False),
    int(Symbol.FILLED_CIRCLE): ("o", True),
}


def fontsize(ch):
    """Font size in points for a PGPLOT character height."""
    return ch * PT_PER_CH


def linewidth(lw):
    """Line width in points for a PGPLOT line width."""
    return max(MIN_LW, PT_PER_LW * lw)


def style_axes(axes):
    """Gives matplotlib Axes the hipercam look: axes, ticks and numbers in
    the axis colour, ticks inward on all four sides."""
    col = rgb(Params["axis.ci"])
    for spine in axes.spines.values():
        spine.set_color(col)
    axes.tick_params(
        axis="both", which="both", direction="in", top=True, right=True,
        colors=col, labelsize=fontsize(Params["axis.number.ch"]),
    )


def _label_offset(p):
    """matplotlib horizontal alignment and extra offset (points) for a
    Text's PGPLOT-style justification (fjust > 1 shifts further left)."""
    if p.fjust < 0.25:
        ha, base = "left", 0.0
    elif p.fjust < 0.75:
        ha, base = "center", 0.5
    else:
        ha, base = "right", 1.0
    # approximate text width: 0.6 em per character
    width = 0.6 * fontsize(p.ch) * len(p.text)
    return ha, -(p.fjust - base) * width


def _create(axes, p, animated):
    if isinstance(p, Polyline):
        (line,) = axes.plot(
            np.asarray(p.x, dtype=float), np.asarray(p.y, dtype=float),
            ls=_LINESTYLES.get(int(p.ls), "-"), color=rgb(p.ci), lw=linewidth(p.lw),
            animated=animated,
        )
        return line

    if isinstance(p, Circle):
        return axes.add_patch(
            _Circle(
                (p.x, p.y), p.r, fill=False, ec=rgb(p.ci), lw=linewidth(p.lw),
                ls=_LINESTYLES.get(int(p.ls), "-"), animated=animated,
            )
        )

    if isinstance(p, Arrow):
        # head size in screen units, as in the other backends
        return axes.annotate(
            "", xy=(p.x2, p.y2), xytext=(p.x1, p.y1),
            arrowprops=dict(
                arrowstyle="-|>", color=rgb(p.ci), lw=linewidth(p.lw),
                mutation_scale=fontsize(1.0), shrinkA=0, shrinkB=0,
            ),
            animated=animated,
        )

    if isinstance(p, Markers):
        marker, filled = _MARKERS.get(int(p.symbol), ("o", True))
        col = rgb(p.ci)
        (line,) = axes.plot(
            np.atleast_1d(np.asarray(p.x, dtype=float)),
            np.atleast_1d(np.asarray(p.y, dtype=float)),
            ls="none", marker=marker, ms=MARKER_PT * p.ch, mec=col,
            mfc=col if filled else "none", animated=animated,
        )
        return line

    if isinstance(p, Text):
        ha, dx = _label_offset(p)
        transform = axes.transData
        if dx:
            transform = offset_copy(transform, fig=axes.figure, x=dx, y=0, units="points")
        return axes.text(
            p.x, p.y, p.text, color=rgb(p.ci), fontsize=fontsize(p.ch), ha=ha,
            va="baseline", rotation=p.angle,
            fontweight="bold" if p.lw >= 3 else "normal",
            transform=transform, clip_on=True, animated=animated,
        )

    raise TypeError(f"unrecognised primitive {p!r}")


def draw(axes, prims, animated=False):
    """Draws primitives on matplotlib Axes; returns the list of artists, one
    per primitive."""
    return [_create(axes, p, animated) for p in prims]


def _update_one(axes, artist, p, animated):
    """Updates an artist made from a primitive of the same kind to new
    positions / sizes; returns the (possibly new) artist."""
    if isinstance(p, (Polyline, Markers)):
        artist.set_data(np.atleast_1d(p.x), np.atleast_1d(p.y))
    elif isinstance(p, Circle):
        artist.set_center((p.x, p.y))
        artist.set_radius(p.r)
    elif isinstance(p, Arrow):
        artist.xy = (p.x2, p.y2)
        artist.set_position((p.x1, p.y1))
    elif isinstance(p, Text):
        artist.set_position((p.x, p.y))
        artist.set_text(p.text)
    else:
        raise TypeError(f"unrecognised primitive {p!r}")
    return artist


def update(axes, artists, prims, animated=False):
    """Updates artists previously returned by :func:`draw` to new primitives
    of the same structure, in place (the list is modified and returned). If
    the structure has changed, the artists are removed and re-created."""
    if len(artists) != len(prims):
        for artist in artists:
            artist.remove()
        artists[:] = draw(axes, prims, animated)
        return artists
    for n, (artist, p) in enumerate(zip(artists, prims)):
        artists[n] = _update_one(axes, artist, p, animated)
    return artists
