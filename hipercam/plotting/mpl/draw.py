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

from ... import defect, utils
from ...core import HipercamError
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



def plot_aperture(ax, aper, label="", ccdAper=None, animated=False, artists=None):
    """Plots an :class:`Aperture` object, returning a list of the artists
    created or updated.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       aper : Aperture
           the :class:`Aperture` to plot

       label : str
           a string label to add

       ccdAper : CcdAper
           needed if plotting multiple apertures with links

       animated : bool
           whether to animate the artist (when creating). This allows later updating
           on the fly using the next argument.

       artists : None | list(artist)
           If not None, this should be the artists returned from a
           previous call to this routine with animated=True. Then the
           objects will be updated rather than created from scratch.
           NB This assumes that the basic structure, i.e. masks, extra
           apertures and links is unchanged, and only updates sizes and
           positions

    Returns a list containing references to all the artists created
    when plotting the Aperture in case of a later need to delete them,
    or to update them by passing back into this routine. Since an Aperture
    can feature masks, extras and links, the list can be quite a long one.

    """

    if artists is None:
        # Draw circles & lines to represent the aperture. Retain list of the
        # artists created
        artists = []

        # target
        artists.append(
            ax.add_patch(
                Circle(
                    (aper.x, aper.y),
                    aper.rtarg,
                    fill=False,
                    color=(
                        rgb(Params["aper.reference.col"])
                        if aper.ref
                        else rgb(Params["aper.target.col"])
                    ),
                    ls="dashdot" if aper.compo else "solid",
                    animated=animated,
                )
            )
        )

        # sky
        artists.append(
            ax.add_patch(
                Circle(
                    (aper.x, aper.y),
                    aper.rsky1,
                    fill=False,
                    color=(
                        rgb(Params["aper.reference.col"])
                        if aper.ref
                        else rgb(Params["aper.sky.col"])
                    ),
                    ls="dashdot" if aper.compo else "solid",
                    animated=animated,
                )
            )
        )

        artists.append(
            ax.add_patch(
                Circle(
                    (aper.x, aper.y),
                    aper.rsky2,
                    fill=False,
                    color=(
                        rgb(Params["aper.reference.col"])
                        if aper.ref
                        else rgb(Params["aper.sky.col"])
                    ),
                    ls="dashdot" if aper.compo else "solid",
                    animated=animated,
                )
            )
        )

        if aper.link != "":
            # indicate a link with an arrow
            if ccdAper is None:
                raise ValueError(
                    "to plot a linked aperture, need to pass through an CcdAper"
                )
            else:
                laper = ccdAper[aper.link]

                # draw arrow starting at target aperture of one
                # aperture to the other.
                p1 = utils.Vec2D(aper.x, aper.y)
                p2 = utils.Vec2D(laper.x, laper.y)
                v = p2 - p1
                uv = v.unit()
                r1 = aper.rtarg * uv
                v -= (aper.rtarg + laper.rtarg) * uv
                p1 += r1
                artists.append(
                    ax.arrow(
                        p1.x,
                        p1.y,
                        v.x,
                        v.y,
                        width=3.0,
                        length_includes_head=True,
                        overhang=0.5,
                        head_width=18,
                        head_length=30,
                        lw=2,
                        color=rgb(Params["aper.link.col"]),
                        animated=animated,
                    )
                )

        # draw dashed lines connecting the aperture to the centres of mask
        # indicated with circles. NB plot returns a list of the lines added, only
        # one in this case, so we extract it rather than storing a list
        for xoff, yoff, r in aper.mask:
            # draw the line
            artists.append(
                ax.plot(
                    [aper.x, aper.x + xoff],
                    [aper.y, aper.y + yoff],
                    "--",
                    color=rgb(Params["aper.mask.col"]),
                    animated=animated,
                )[0]
            )

            # and now the circle
            artists.append(
                ax.add_patch(
                    Circle(
                        (aper.x + xoff, aper.y + yoff),
                        r,
                        fill=False,
                        ls="dashed",
                        color=rgb(Params["aper.mask.col"]),
                        animated=animated,
                    )
                )
            )

        # draw dashed lines connecting the aperture to the centres of extras
        # indicated with circles. NB plot returns a list of the lines added, only
        # one in this case, so we extract it rather than storing a list
        for xoff, yoff in aper.extra:
            # draw the line
            artists.append(
                ax.plot(
                    [aper.x, aper.x + xoff],
                    [aper.y, aper.y + yoff],
                    "--",
                    color=rgb(Params["aper.extra.col"]),
                    animated=animated,
                )[0]
            )

            # and now the circle
            artists.append(
                ax.add_patch(
                    Circle(
                        (aper.x + xoff, aper.y + yoff),
                        aper.rtarg,
                        fill=False,
                        ls="dashed",
                        color=rgb(Params["aper.extra.col"]),
                        animated=animated,
                    )
                )
            )

        if label != "":
            artists.append(
                ax.text(
                    aper.x - aper.rsky2,
                    aper.y - aper.rsky2,
                    label,
                    color=rgb(Params["aper.label.col"]),
                    ha="right",
                    va="top",
                    bbox=dict(ec="0.8", fc="0.8", alpha=0.7, boxstyle="round, pad=0"),
                    clip_on=True,
                    animated=animated,
                )
            )
    else:
        # Update rather than create the artists. The update assumes
        # only that positions and sizes change. One exception is the
        # arrow used for links which is first removed then re-created.

        # counter within the list of artists
        n = 0

        # target
        circ = artists[n]
        circ.set_center((aper.x, aper.y))
        circ.set_radius(aper.rtarg)
        n += 1

        # sky
        circ = artists[n]
        circ.set_center((aper.x, aper.y))
        circ.set_radius(aper.rsky1)
        n += 1

        circ = artists[n]
        circ.set_center((aper.x, aper.y))
        circ.set_radius(aper.rsky2)
        n += 1

        if aper.link != "":
            # indicate a link with an arrow
            if ccdAper is None:
                raise ValueError(
                    "to plot a linked aperture, need to pass through a CcdAper"
                )
            else:
                laper = ccdAper[aper.link]

                # draw arrow starting at target aperture of one
                # aperture to the other.
                p1 = utils.Vec2D(aper.x, aper.y)
                p2 = utils.Vec2D(laper.x, laper.y)
                v = p2 - p1
                uv = v.unit()
                r1 = aper.rtarg * uv
                v -= (aper.rtarg + laper.rtarg) * uv
                p1 += r1

                # Seems to be no easy way to update a FancyArrow
                # just remove then recreate. Hope it works.
                artists[n].remove()
                artists[n] = ax.arrow(
                    p1.x,
                    p1.y,
                    v.x,
                    v.y,
                    width=3.0,
                    length_includes_head=True,
                    overhang=0.5,
                    head_width=18,
                    head_length=30,
                    lw=2,
                    color=rgb(Params["aper.link.col"]),
                    animated=animated,
                )
                n += 1

        # draw dashed lines connecting the aperture to the centres of mask
        # indicated with circles. NB plot returns a list of the lines added, only
        # one in this case, so we extract it rather than storing a list
        for xoff, yoff, r in aper.mask:
            # draw the line
            line = artists[n]
            line.set_data([aper.x, aper.x + xoff], [aper.y, aper.y + yoff])
            n += 1

            # and now the circle
            circ = artists[n]
            circ.set_center((aper.x + xoff, aper.y + yoff))
            circ.set_radius(r)
            n += 1

        # draw dashed lines connecting the aperture to the centres of extras
        # indicated with circles. NB plot returns a list of the lines added, only
        # one in this case, so we extract it rather than storing a list
        for xoff, yoff in aper.extra:
            # draw the line
            line = artists[n]
            line.set_data([aper.x, aper.x + xoff], [aper.y, aper.y + yoff])
            n += 1

            # and now the circle
            circ = artists[n]
            circ.set_center((aper.x + xoff, aper.y + yoff))
            circ.set_radius(aper.rtarg)
            n += 1

        if label != "":
            text = artists[n]
            text.set_position((aper.x - aper.rsky2, aper.y - aper.rsky2))
            n += 1

    return artists



def plot_ccd_apertures(ax, ccdAper, animated=False, artists=None):
    """Plots a :class:`CcdAper` object, returning references to the plot
    objects.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       ccdAper : CcdAper
           the :class:`CcdAper` to plot

       animated : bool
           whether any artists created or updated are animated (had
           better be in the update case)

       artists : None | dict
           If not None, should be a saved version of the dict of
           returned from a previous call to this routine with
           animated=True. In this case they are updated rather
           than re-created.

    Returns a dict keyed on the same keys as ccdAper but containing
    the artists used to plot each Aperture. This can be used to delete
    or update them if need be.
    """

    pobjs = {}
    if ccdAper is not None:
        for key, aper in ccdAper.items():
            if artists is None:
                pobjs[key] = plot_aperture(ax, aper, key, ccdAper, animated)
            else:
                pobjs[key] = plot_aperture(ax, aper, key, ccdAper, animated, artists[key])

    return pobjs



def plot_defect(ax, dfct, animated=False, artists=None):
    """Plots a :class:`Defect` object, returning a list of
    the artists created.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       dfct : Defect
           the :class:`Defect` to plot

       animated : bool
           whether to animate the artist (when creating). This allows later updating
           on the fly using the next argument.

       artists : None | list(artist)
           If not None, this should be the artists returned from a
           previous call to this routine with animated=True. Then the
           objects will be updated rather than created from scratch.

    Returns a reference to the list of artists created in case of a
    later need to delete or update them.

    """

    if artists is None:
        # create plot objects

        if isinstance(dfct, defect.Point):
            if dfct.severity == defect.Severity.MODERATE:
                artists = ax.plot(
                    dfct.x,
                    dfct.y,
                    "o",
                    color=rgb(Params["defect.moderate.col"]),
                    ms=3,
                    animated=animated,
                )
            elif dfct.severity == defect.Severity.SEVERE:
                artists = ax.plot(
                    dfct.x,
                    dfct.y,
                    "o",
                    color=rgb(Params["defect.severe.col"]),
                    ms=3,
                    animated=animated,
                )

        elif isinstance(dfct, defect.Line):
            if dfct.severity == defect.Severity.MODERATE:
                artists = ax.plot(
                    [dfct.x1, dfct.x2],
                    [dfct.y1, dfct.y2],
                    "--",
                    color=rgb(Params["defect.moderate.col"]),
                    animated=animated,
                )
            elif dfct.severity == defect.Severity.SEVERE:
                artists = ax.plot(
                    [dfct.x1, dfct.x2],
                    [dfct.y1, dfct.y2],
                    color=rgb(Params["defect.severe.col"]),
                    animated=animated,
                )

        elif isinstance(dfct, defect.Hot):
            if dfct.severity == defect.Severity.MODERATE:
                col = rgb(Params["defect.moderate.col"])
            elif dfct.severity == defect.Severity.SEVERE:
                col = rgb(Params["defect.severe.col"])

            artists = [
                ax.text(
                    dfct.x,
                    dfct.y,
                    f"{int(round(dfct.rate))}",
                    color=col,
                    ha="center",
                    va="center",
                    bbox=dict(ec="0.8", fc="0.8", alpha=0.5, boxstyle="round, pad=0"),
                    clip_on=True,
                    animated=animated,
                )
            ]

        else:
            raise HipercamError(f"Did not recognise Defect: {type(dfct)}")

    else:
        # update previously created artists
        if isinstance(dfct, defect.Point):
            artists[0].set_data((dfct.x,), (dfct.y,))

        elif isinstance(dfct, defect.Line):
            artists[0].set_data([dfct.x1, dfct.x2], [dfct.y1, dfct.y2])

        elif isinstance(dfct, defect.Hot):
            artists[0].set_position((dfct.x, dfct.y))

        else:
            raise HipercamError("Did not recognise Defect")

    return artists



def plot_ccd_defects(ax, ccdDefect, animated=False, artists=None):
    """Plots a :class:`CcdDefect` object, returning references to the
    artists.

    Arguments::

       ax : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       ccdDefect : CcdDefect
           the :class:`CcdDefect` to plot

       animated : bool
           whether any artists created or updated are animated (had
           better be in the update case)

       artists : None | dict
           If not None, should be a saved version of the dict of
           returned from a previous call to this routine with
           animated=True. In this case they are updated rather
           than re-created.

    Returns a dict keyed on the same keys as ccdDefect with values
    storing the artists for each Defect. This can be used to delete
    or update them (if animated) if need be.

    """
    pobjs = {}
    if ccdDefect is not None:
        for key, dfct in ccdDefect.items():
            if artists is None:
                pobjs[key] = plot_defect(ax, dfct, animated)
            else:
                pobjs[key] = plot_defect(ax, dfct, animated, artists[key])

    return pobjs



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
            )

        else:
            raise TypeError(f"unrecognised primitive {p!r}")

        artist.set_animated(animated)
        artists.append(ax.add_artist(artist))

    return artists
