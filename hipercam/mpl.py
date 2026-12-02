# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
matplotlib plotting functions.

These draw hipercam objects (CCDs, apertures, defects, fringe pairs) on
matplotlib Axes and return the artists created, so that interactive tools
can remove them or, for blitted animation (animated=True), update them in
place by passing them back via 'artists'.

Apertures, defects and fringe pairs are defined once, in
:mod:`hipercam.plotting.overlays`, and drawn in the same style as all other
hipercam plots (:mod:`hipercam.plotting.style`), by
:mod:`hipercam.plotting.mplart`.
"""

from collections.abc import MutableMapping

from matplotlib.colors import to_rgb

from .core import *
from .window import *
from .group import *
from .ccd import *
from . import utils
from . import defect
from .plotting import mplart, overlays
from .plotting import style as _style
from .plotting.primitives import Text, rect
from .plotting.scaling import intensity_limits

#: font scale factor from the environment variable HIPERCAM_MPL_FSCALE
#: (HIPERCAM_PLOT_FSCALE applies too)
SCALE_FACTOR = mplart.MPL_FSCALE


class _Params(MutableMapping):
    """The look-and-feel settings in matplotlib units: colours ('.col' keys)
    as (r,g,b) and font sizes ('.fs' keys) in points. This is a view of
    :data:`hipercam.plotting.style.Params`, the single definition used by
    all hipercam plotting; setting a value here changes it everywhere."""

    _KEYS = (
        "axis.label.fs",
        "axis.label.col",
        "axis.number.fs",
        "axis.col",
        "ccd.box.col",
        "win.label.fs",
        "win.label.col",
        "win.box.col",
        "aper.target.col",
        "aper.reference.col",
        "aper.sky.col",
        "aper.label.col",
        "aper.link.col",
        "aper.mask.col",
        "aper.extra.col",
        "defect.moderate.col",
        "defect.severe.col",
    )

    @staticmethod
    def _target(key):
        if key.endswith(".col"):
            return key[:-4] + ".ci", True
        if key.endswith(".fs"):
            return key[:-3] + ".ch", False
        raise KeyError(key)

    def __getitem__(self, key):
        skey, colour = self._target(key)
        value = _style.Params[skey]
        return _style.rgb(value) if colour else mplart.fontsize(value)

    def __setitem__(self, key, value):
        skey, colour = self._target(key)
        if skey not in _style.Params:
            raise KeyError(key)
        _style.Params[skey] = to_rgb(value) if colour else value / mplart.PT_PER_CH

    def __delitem__(self, key):
        raise TypeError("hipercam.mpl.Params entries cannot be deleted")

    def __iter__(self):
        return iter(self._KEYS)

    def __len__(self):
        return len(self._KEYS)

    def __repr__(self):
        return repr(dict(self))


#: look-and-feel settings (see :class:`_Params`)
Params = _Params()


def _draw(axes, prims, animated, artists):
    if artists is None:
        return mplart.draw(axes, prims, animated)
    return mplart.update(axes, artists, prims, animated)


def _win_prims(win, label):
    P = _style.Params
    left, right, bottom, top = win.extent()
    prims = [rect(left, right, bottom, top, P["win.box.ci"])]
    if label != "":
        prims.append(
            Text(left, bottom, label, P["win.label.ci"], P["win.label.ch"], 0.0, 1.3)
        )
    return prims


def pWin(axes, win, label="", animated=False, artists=None):
    """
    Plots boundary of a :class:`Winhead` as a line and optionally
    labels it.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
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
    return _draw(axes, _win_prims(win, label), animated, artists)


def pWind(axes, wind, vmin, vmax, label="", cmap="Greys", animated=False, artists=None):
    """Plots :class:`Window` as an image with a line border.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       wind : Window
           the :class:`Window` to plot

       vmin : float
           image value at minimum intensity

       vmax : float
           image value at maximum intensity

       label : str
           label to attach to the Window

       cmap : str
           matplotlib colour map ('Greys', the default, shows low values
           white and high values black as all hipercam image plots do)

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
    if artists is None:
        left, right, bottom, top = wind.extent()
        artists = [
            axes.imshow(
                wind.data,
                extent=(left, right, bottom, top),
                aspect="equal",
                origin="lower",
                cmap=cmap,
                interpolation="nearest",
                vmin=vmin,
                vmax=vmax,
                animated=animated,
            )
        ]
        artists += pWin(axes, wind, label, animated)
    else:
        img = artists[0]
        img.set_data(wind.data)
        img.set_clim(vmin, vmax)
    return artists


def pCcd(
    axes,
    ccd,
    iset="p",
    plo=5.0,
    phi=95.0,
    dlo=0.0,
    dhi=1000.0,
    tlabel="",
    xlabel="X",
    ylabel="Y",
    xlo=None,
    xhi=None,
    ylo=None,
    yhi=None,
    cmap="Greys",
    animated=False,
    artists=None,
):
    """Plots :class:`CCD` as a set of :class:`Window` objects correctly
    positioned with respect to each other.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       ccd : CCD
           the :class:`CCD` to plot

       iset : str
           how to set the intensity scale to be used. 'p' for percentiles (set
           using plo and phi); 'a' for automatic min/max range; 'd' for direct
           value set using dlo and dhi.

       plo : float
           lower percentile limit to use (if iset='p')

       phi : float
           upper percentile limit to use (if iset='p')

       dlo : float
           value to use for lower intensity limit (if iset='d')

       dhi : float
           value to use for upper intensity limit (if iset='d')

       tlabel : str
           label to use for top of plot

       xlabel : str
           label for X axis

       ylabel : str
           label for Y axis

       xlo : int | None
           left-hand limit to define region for computing percentile

       xhi : int | None
           right-hand limit to define region for computing percentile

       ylo : int | None
           lower limit to define region for computing percentile

       yhi : int | None
           upper limit to define region for computing percentile

       cmap : str
           matplotlib colour map

       animated : bool
           whether any artists created or updated are animated (had
           better be in the update case)

       artists : None | dict
           If not None, should be a saved version of the dict of
           returned from a previous call to this routine with
           animated=True. In this case they are updated rather
           than re-created.

    Returns: (vmin,vmax,artists), the intensity limits used and
    a dictionary, the values of which are all lists of artists.

    """
    vmin, vmax = intensity_limits(ccd, iset, plo, phi, dlo, dhi, xlo, xhi, ylo, yhi)

    if artists is None:
        P = _style.Params
        mplart.style_axes(axes)

        artists = {}
        for key, wind in ccd.items():
            artists[key] = pWind(axes, wind, vmin, vmax, key, cmap, animated)

        # outermost border of the CCD
        artists["border"] = mplart.draw(
            axes, [rect(0.5, ccd.nxtot + 0.5, 0.5, ccd.nytot + 0.5, P["ccd.box.ci"])],
            animated,
        )

        label = dict(
            color=_style.rgb(P["axis.label.ci"]),
            fontsize=mplart.fontsize(P["axis.label.ch"]),
            animated=animated,
        )
        artists["labels"] = []
        if tlabel != "":
            artists["labels"].append(axes.set_title(tlabel, **label))
        if xlabel != "":
            artists["labels"].append(axes.set_xlabel(xlabel, **label))
        if ylabel != "":
            artists["labels"].append(axes.set_ylabel(ylabel, **label))

    else:
        # only need to update the images
        for key, wind in ccd.items():
            artists[key] = pWind(
                axes, wind, vmin, vmax, key, cmap, animated, artists[key]
            )

    return (vmin, vmax, artists)


def pAper(axes, aper, label="", ccdAper=None, animated=False, artists=None):
    """Plots an :class:`Aperture` object, returning a list of the artists
    created or updated.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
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

    Returns a list containing references to all the artists created
    when plotting the Aperture in case of a later need to delete them,
    or to update them by passing back into this routine. They are, in
    order: target and two sky circles, the link arrow (if linked), a line
    and circle for each mask, a line and circle for each extra aperture,
    and the label (if any).

    """
    return _draw(axes, overlays.aperture(aper, label, ccdAper), animated, artists)


def pCcdAper(axes, ccdAper, animated=False, artists=None):
    """Plots a :class:`CcdAper` object, returning references to the plot
    objects.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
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
                pobjs[key] = pAper(axes, aper, key, ccdAper, animated)
            else:
                pobjs[key] = pAper(axes, aper, key, ccdAper, animated, artists[key])

    return pobjs


def pDefect(axes, dfct, animated=False, artists=None):
    """Plots a :class:`Defect` object, returning a list of
    the artists created.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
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
    return _draw(axes, overlays.defect(dfct), animated, artists)


def pCcdDefect(axes, ccdDefect, animated=False, artists=None):
    """Plots a :class:`CcdDefect` object, returning references to the
    artists.

    Arguments::

       axes      : :class:`matplotlib.axes.Axes`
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
                pobjs[key] = pDefect(axes, dfct, animated)
            else:
                pobjs[key] = pDefect(axes, dfct, animated, artists[key])

    return pobjs


def pFringePair(axes, fpair):
    """Plots a :class:`FringePair` object, returning
    a list of artists created.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       fpair : FringePair
           the :class:`FringePair` to plot

    """
    return mplart.draw(axes, overlays.fringe_pair(fpair))


def pCcdFringePair(axes, ccdFringePair):
    """Plots a :class:`CcdFringePair` object, returning references to the plot
    objects.

    Arguments::

       axes : :class:`matplotlib.axes.Axes`
           the Axes to plot to.

       ccdFringePair : CcdFringePair
           the :class:`CcdFringePair` to plot

    Returns a dict keyed on the same keys as ccdFringePair containing
    lists of the artists used to plot each FringePair. This can be used
    to delete them if need be.

    """
    pobjs = {}
    for key, fpair in ccdFringePair.items():
        pobjs[key] = pFringePair(axes, fpair)

    return pobjs
