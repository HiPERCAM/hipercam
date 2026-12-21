# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Draws hipercam's objects on matplotlib axes: windows, CCDs, apertures, defects
and fringe pairs.
"""

from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.text import Annotation

from .. import overlays
from ..primitives import Arrow, Markers, Polyline, Text
from ..primitives import Circle as CirclePrimitive
from ..style import LineStyle, Params, Symbol, rgb

#: matplotlib's markers for the style's symbols, and whether they are filled
MPL_SYMBOLS = {
    Symbol.DOT: (".", True),
    Symbol.PLUS: ("+", True),
    Symbol.STAR: ("*", True),
    Symbol.CIRCLE: ("o", False),
    Symbol.CROSS: ("x", True),
    Symbol.SQUARE: ("s", False),
    Symbol.OPEN_TRIANGLE: ("^", False),
    Symbol.FILLED_CIRCLE: ("o", True),
}

#: matplotlib's line styles for the style's line styles
MPL_LINE_STYLES = {
    LineStyle.SOLID: "solid",
    LineStyle.DASHED: "dashed",
    LineStyle.DOT_DASH: "dashdot",
    LineStyle.DOTTED: "dotted",
}

#: length of an arrow's head, points
ARROW_HEAD_PT = 10

#: width of a character as a fraction of the font size, roughly, for text
#: justified beyond its right-hand end (see plot_primitives)
CHAR_WIDTH = 0.6


def plot_window(ax, win, label="", animated=False, artists=None):
    """
    Plots boundary of a :class:`Winhead` as a line and optionally
    labels it.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       win : :class:`Winhead`
           the :class:`Winhead` to plot

       label : str
           label to attach to the Winhead.

       animated : bool
           whether any artists created or updated are animated (had
           better be in the update case)

       artists : None | list(Artist)
           If not None, should be a saved version of a list of
           returned from a previous call to this routine with
           animated=True. In this case they are updated rather
           than re-created.

    Returns with a list of created / updated artists.

    """

    left, right, bottom, top = win.extent()

    if artists is None:
        artists = []
        artists.append(
            ax.plot(
                [left, right, right, left, left],
                [bottom, bottom, top, top, bottom],
                color=rgb(Params["win.box.col"]),
                animated=animated,
            )[0]
        )

        if label != "":
            artists.append(
                ax.text(
                    left - 3,
                    bottom - 3,
                    label,
                    fontsize=Params["win.label.fs"],
                    color=rgb(Params["win.label.col"]),
                    ha="right",
                    va="top",
                    clip_on=True,
                    animated=animated,
                )
            )
    else:
        # just update. not sure why one would ever want to do this ...
        line = artists[0]
        line.set_data(
            [left, right, right, left, left], [bottom, bottom, top, top, bottom]
        )

        if label != "":
            text = artists[1]
            text.set_position((left - 3, bottom - 3))

    return artists



def plot_window_data(ax, wind, vmin, vmax, label="", cmap="Greys", animated=False, artists=None):
    """Plots :class:`Window` as an image with a line border.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       wind : Window
           the :class:`Window` to plot

       vmin : float
           image value at minimum intensity

       vmax : float
           image value at maximum intensity

       label : str
           label to attach to the Window

       animated : bool
           whether any artists created or updated are animated (had
           better be in the update case)

       artists : None | list(Artist)
           If not None, should be a saved version of a list of
           returned from a previous call to this routine with
           animated=True. In this case they are updated rather
           than re-created. NB the border is assumed fixed and
           not updated, i.e. only the image is updated for new
           data and scaling.

    Returns with a list of created / updated artists.
    """
    left, right, bottom, top = wind.extent()

    if artists is None:
        artists = []

        # plot image
        artists.append(
            ax.imshow(
                wind.data,
                extent=(left, right, bottom, top),
                aspect="equal",
                origin="lower",
                cmap=cmap,
                interpolation="nearest",
                interpolation_stage="data",
                vmin=vmin,
                vmax=vmax,
                animated=animated,
            )
        )

        # plot window border
        alist = plot_window(ax, wind, label, animated)
        artists += alist

    else:
        # update only

        img = artists[0]
        img.set_data(wind.data)
        img.set_clim(vmin, vmax)

    return artists



def plot_ccd(
    ax,
    ccd,
    vmin=None,
    vmax=None,
    cmap="Greys",
    tlabel="",
    xlabel="X",
    ylabel="Y",
    animated=False,
    artists=None,
):
    """Plots :class:`CCD` as a set of :class:`Window` objects correctly
    positioned with respect to each other.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       ccd : CCD
           the :class:`CCD` to plot

       vmin : float | None
           image value at minimum intensity

       vmax : float | None
           image value at maximum intensity

       cmap : str
           the name of the matplotlib colormap to use

       tlabel : str
           label to use for top of plot

       xlabel : str
           label for X axis

       ylabel : str
           label for Y axis

       animated : bool
           whether any artists created or updated are animated (had
           better be in the update case)

       artists : None | dict
           If not None, should be a saved version of the dict of
           returned from a previous call to this routine with
           animated=True. In this case they are updated rather
           than re-created.

    Returns: a dictionary, the values of which are all artists or lists of artists:
    - <wnam>:  the artists for Windows with name <wnam>, returned from plot_window_data
    - "border" : the artist for the CCD border
    - "labels" : list of artists for the title and axis labels

    """
    if artists is None:
        # create the artists
        artists = {}

        # plot each window in the CCD
        for key, wind in ccd.items():
            artists[key] = plot_window_data(ax, wind, vmin, vmax, key, cmap, animated)

        # plot outermost border of CCD
        artists["border"] = ax.plot(
            [0.5, ccd.nxtot + 0.5, ccd.nxtot + 0.5, 0.5, 0.5],
            [0.5, 0.5, ccd.nytot + 0.5, ccd.nytot + 0.5, 0.5],
            color=rgb(Params["ccd.box.col"]),
            animated=animated,
        )

        ax.tick_params(labelsize=Params["axis.number.fs"])

        # plot labels
        artists["labels"] = []
        if tlabel != "":
            artists["labels"].append(
                ax.set_title(
                    tlabel,
                    color=rgb(Params["axis.label.col"]),
                    fontsize=Params["axis.label.fs"],
                    animated=animated,
                )
            )
        if xlabel != "":
            artists["labels"].append(
                ax.set_xlabel(
                    xlabel,
                    color=rgb(Params["axis.label.col"]),
                    fontsize=Params["axis.label.fs"],
                    animated=animated,
                )
            )
        if ylabel != "":
            artists["labels"].append(
                ax.set_ylabel(
                    ylabel,
                    color=rgb(Params["axis.label.col"]),
                    fontsize=Params["axis.label.fs"],
                    animated=animated,
                )
            )

    else:
        # only need to update the images
        for key, wind in ccd.items():
            artists[key] = plot_window_data(
                ax, wind, vmin, vmax, key, cmap, animated, artists[key]
            )

    return artists



def plot_aperture(ax, aper, label="", ccdAper=None, animated=False):
    """Plots an :class:`Aperture` as every backend draws it (see
    :func:`hipercam.plotting.overlays.aperture`), returning a list of the
    artists created, so that they can be removed when it changes.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       aper : Aperture
           the :class:`Aperture` to plot

       label : str
           a string label to add

       ccdAper : CcdAper
           needed if the aperture is linked to another

       animated : bool
           whether the artists are animated
    """
    return plot_primitives(ax, overlays.aperture(aper, label, ccdAper), animated)


def plot_ccd_apertures(ax, ccdAper, animated=False):
    """Plots a :class:`CcdAper` (None for nothing), returning a dict keyed
    on the same keys, of lists of the artists that draw each
    :class:`Aperture` (see :func:`plot_aperture`)."""
    if ccdAper is None:
        return {}
    return {
        key: plot_aperture(ax, aper, key, ccdAper, animated)
        for key, aper in ccdAper.items()
    }


def plot_defect(ax, dfct, animated=False):
    """Plots a :class:`Defect` as every backend draws it (see
    :func:`hipercam.plotting.overlays.defect`), returning a list of the
    artists created (empty for a defect of neither moderate nor severe
    severity, which is not drawn)."""
    return plot_primitives(ax, overlays.defect(dfct), animated)


def plot_ccd_defects(ax, ccdDefect, animated=False):
    """Plots a :class:`CcdDefect` (None for nothing), returning a dict keyed
    on the same keys, of lists of the artists that draw each
    :class:`Defect` (see :func:`plot_defect`)."""
    if ccdDefect is None:
        return {}
    return {key: plot_defect(ax, dfct, animated) for key, dfct in ccdDefect.items()}


def plot_fringe_pair(ax, fpair):
    """Plots a :class:`FringePair` object, returning
    a list of artists created.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       fpair : FringePair
           the :class:`FringePair` to plot

    """

    return ax.plot(
        [fpair.x1, fpair.x2],
        [fpair.y1, fpair.y2],
        mfc="b",
        mec="b",
        color="r",
        marker="o",
        lw=4,
    )



def plot_ccd_fringe_pairs(ax, ccdFringePair):
    """Plots a :class:`CcdFringePair` object, returning references to the plot
    objects.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       ccdFringePair : CcdFringePair
           the :class:`CcdFringePair` to plot

    Returns a Group keyed on the same keys as ccdFringePair but
    containing tuples of the plot objects used to plot each
    Defect. This can be used to delete them if need be.

    """
    pobjs = {}
    for key, fpair in ccdFringePair.items():
        pobjs[key] = plot_fringe_pair(ax, fpair)

    return pobjs


def plot_profile_fit(ax, pfit, animated=False):
    """Plots a profile fit target, a :class:`hipercam.fitting.Pfit`, on
    matplotlib axes 'ax' as its search box, a circle of radius FWHM and a dot
    for the target. Returns the three artists, (dot, circle, box), which can
    be animated if they are to be updated.
    """
    xlo, xhi, ylo, yhi = pfit.region()

    (sbox,) = ax.plot(
        [xlo, xhi, xhi, xlo, xlo],
        [ylo, ylo, yhi, yhi, ylo],
        color="b",
        animated=animated,
    )
    circ = Circle(
        (pfit.x, pfit.y), pfit.fwhm, fill=False, color="g", animated=animated
    )
    ax.add_patch(circ)
    (dot,) = ax.plot(pfit.x, pfit.y, ".g", animated=animated)
    return (dot, circ, sbox)


def marker_style(symbol, ms, colour):
    """Keyword arguments of :meth:`matplotlib.axes.Axes.plot` that draw
    markers, no line, for a :class:`hipercam.plotting.style.Symbol`, 'ms'
    points wide."""
    marker, filled = MPL_SYMBOLS[symbol]
    col = rgb(colour)
    return dict(
        linestyle="none",
        marker=marker,
        markersize=ms,
        color=col,
        markeredgecolor=col,
        markerfacecolor=col if filled else "none",
    )


def text_box():
    """matplotlib's bbox for text drawn on a box (Text.box)."""
    col = rgb(Params["text.box.col"])
    return dict(ec=col, fc=col, alpha=Params["text.box.alpha"], boxstyle="round, pad=0")


def plot_primitives(ax, prims, animated=False):
    """Draws the primitives of :mod:`hipercam.plotting.primitives` on
    matplotlib axes 'ax'. Returns the list of artists created, which can be
    animated. They do not change the axes' data limits (so autoscaling
    ignores them), which saves time: working out a circle's limits takes as
    long as drawing it several times.

    Text is placed as PGPLOT's pgptxt places it: 'fjust' 0 puts (x, y) at
    the left of the string, 0.5 at its centre and 1 at its right; beyond 1,
    the text is moved further left by that fraction of its width, estimated
    from its length. Text whose position lies outside the axes is not drawn.
    """
    artists = []
    for p in prims:
        if isinstance(p, Polyline):
            artist = Line2D(
                np.asarray(p.x, dtype=float), np.asarray(p.y, dtype=float),
                color=rgb(p.col), lw=p.lw, linestyle=MPL_LINE_STYLES[p.ls],
            )

        elif isinstance(p, CirclePrimitive):
            artist = Circle(
                (p.x, p.y), p.r, fill=False, edgecolor=rgb(p.col), lw=p.lw,
                linestyle=MPL_LINE_STYLES[p.ls],
            )

        elif isinstance(p, Arrow):
            artist = FancyArrowPatch(
                (p.x1, p.y1), (p.x2, p.y2), arrowstyle="-|>",
                mutation_scale=ARROW_HEAD_PT, shrinkA=0, shrinkB=0,
                color=rgb(p.col), lw=p.lw,
            )

        elif isinstance(p, Markers):
            artist = Line2D(
                np.array(p.x, dtype=float, ndmin=1), np.array(p.y, dtype=float, ndmin=1),
                **marker_style(p.symbol, p.ms, p.col),
            )

        elif isinstance(p, Text):
            ha = "left" if p.fjust < 0.25 else "center" if p.fjust < 0.75 else "right"
            shift = -max(0.0, p.fjust - 1) * CHAR_WIDTH * p.fs * len(p.text)
            artist = Annotation(
                p.text, (p.x, p.y), xytext=(shift, 0), textcoords="offset points",
                ha=ha, va="baseline", rotation=p.angle, rotation_mode="anchor",
                color=rgb(p.col), fontsize=p.fs,
                fontweight="bold" if p.bold else "normal", annotation_clip=True,
                bbox=text_box() if p.box else None,
            )

        else:
            raise TypeError(f"unrecognised primitive {p!r}")

        artist.set_animated(animated)
        artists.append(ax.add_artist(artist))

    return artists
