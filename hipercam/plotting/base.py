"""
Abstract interfaces that every plotting backend implements.

The model is deliberately small:

* a :class:`Figure` is a plot window (or hardcopy file);
* it is divided either into a grid of :class:`ImagePanel` (CCD images with
  overlays) or into a vertical stack of :class:`XYPanel` sharing the X axis
  (light curves and similar);
* an :class:`XYPanel` holds :class:`Series` of (t, f, fe, symbol) points.

All arguments are plain data (numbers, strings, numpy arrays, and the
records of :mod:`hipercam.plotting.primitives`) so that a backend can hand
them to another process. Drawing may be buffered until :meth:`Figure.refresh`
is called; callers should call it once per frame / update.
"""

import time
from abc import ABC, abstractmethod
from dataclasses import dataclass

from . import overlays
from .scaling import intensity_limits

__all__ = ("Figure", "ImagePanel", "XYPanel", "Series", "PanelSpec")


@dataclass
class PanelSpec:
    """Definition of one panel of a stack of XY panels.

    Arguments::

      ylabel : str
          Y axis label

      x1, x2, y1, y2 : float
          initial plot limits. y1 > y2 gives an inverted Y axis (magnitudes)

      height : float
          height relative to the other panels of the stack
    """

    ylabel: str = ""
    x1: float = 0.0
    x2: float = 1.0
    y1: float = 0.0
    y2: float = 1.0
    height: float = 1.0


class Figure(ABC):
    """A plot window or hardcopy file. Create with
    :func:`hipercam.plotting.open_figure`."""

    #: True if the figure is an on-screen window
    interactive = False

    #: True if :meth:`events` can report key presses made while a program
    #: is running
    live_events = False

    @property
    def is_open(self):
        """False once the user has closed the window, so that a program can
        stop (or stop drawing in it). Backends that cannot tell report True."""
        return True

    def geometry(self):
        """The window's geometry, (width, height, xpos, ypos): its size in
        inches and the position of its top-left corner in screen pixels,
        positions None where the backend cannot tell. After the user has
        closed the window, its geometry when it closed. None if there is no
        window (a file, or no plotting) or nothing can be told, and once the
        program has closed the figure. See :mod:`hipercam.plotting.memory`."""
        return None

    @abstractmethod
    def image_panels(self, titles, nx, region, cmap=None):
        """Divides the figure into a grid nx panels across, one per title,
        each showing X/Y axes with equal scales over region, (xlo, xhi, ylo,
        yhi).
        'cmap' names a matplotlib colour map for the images (None for the
        standard greyscale; see :mod:`hipercam.plotting.cmaps`; backends
        that cannot show colour maps use greyscale). Returns the list of
        :class:`ImagePanel`. Call once."""

    def cursor(self, x, y, panel=0):
        """Waits for the user to press a key or click with the cursor over
        any of the image panels. The cursor starts at (x, y) in image panel
        number 'panel'. Returns (panel, x, y, key) where panel is the number
        of the image panel the cursor was over, and key is as for
        :meth:`ImagePanel.cursor`."""
        raise NotImplementedError

    def events(self):
        """Returns, without waiting, the keys pressed over image panels
        since the last call, as a list of (panel, x, y, key). Backends that
        cannot do this (see :attr:`live_events`) return []."""
        return []

    @abstractmethod
    def xy_panels(self, specs, xlabel=""):
        """Divides the figure into a vertical stack of panels sharing their X
        axis, defined by the list of :class:`PanelSpec`, top panel first. The
        X axis is labelled (with 'xlabel') only on the bottom panel. Returns
        the list of :class:`XYPanel`. Call once."""

    @abstractmethod
    def refresh(self):
        """Makes sure everything drawn so far is displayed."""

    def idle(self, seconds):
        """Waits for 'seconds', keeping the display responsive."""
        self.refresh()
        if seconds > 0:
            time.sleep(seconds)

    def hold(self):
        """Called at the end of a program. Backends whose windows would
        otherwise vanish when the program exits can wait here until the user
        has finished looking at them."""

    @abstractmethod
    def close(self):
        """Finishes with the figure (writes hardcopy files)."""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


class ImagePanel(ABC):
    """A panel showing a CCD image with overlays."""

    @abstractmethod
    def show_ccd(self, ccd, vmin, vmax):
        """Displays a :class:`hipercam.CCD` with intensity range vmin (white)
        to vmax (black), with window outlines and labels and the outline of
        the CCD. Removes overlays drawn over any previous image."""

    @abstractmethod
    def draw(self, primitives):
        """Draws a list of primitives over the image."""

    @abstractmethod
    def clear_overlays(self):
        """Removes the overlays (backends that cannot do this may ignore it;
        show_ccd paints over them in any case)."""

    @abstractmethod
    def cursor(self, x, y):
        """Waits for the user to press a key or click with the cursor over
        this panel. (x, y) is the initial cursor position. Returns (x, y, key)
        where key is the character typed, or 'left', 'middle' or 'right' for
        a mouse button. If the window is closed, key is 'q'."""

    def plot_ccd(self, ccd, mode, limits=None, region=None):
        """Works out the intensity range (see
        :func:`hipercam.plotting.scaling.intensity_limits` for the arguments)
        and shows the CCD. Returns (vmin, vmax);
        nothing is shown if they could not be determined (None)."""
        vmin, vmax = intensity_limits(ccd, mode, limits, region)
        if vmin is not None:
            self.show_ccd(ccd, vmin, vmax)
        return vmin, vmax

    def apertures(self, ccdaper):
        """Draws a :class:`hipercam.CcdAper`."""
        self.draw(overlays.ccd_apertures(ccdaper))

    def defects(self, ccd_dfct):
        """Draws a :class:`hipercam.defect.CcdDefect`."""
        self.draw(overlays.ccd_defects(ccd_dfct))


class XYPanel(ABC):
    """A panel of a stack of XY plots."""

    @abstractmethod
    def series(self, dcol, ecol=None, ms=None):
        """Adds a new series of points plotted in colour dcol with error bars
        in colour ecol (None for no error bars), as names or (r,g,b) (see
        :mod:`hipercam.plotting.style`). ms is the marker size in points
        (default the style's 'lc.symbol.ms'). Returns a :class:`Series`."""

    @abstractmethod
    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        """Sets plot limits; None leaves a limit unchanged. y1 > y2 inverts
        the Y axis. Only the axes given are reset: e.g. setting just the X
        limits keeps any zoom the user has applied in Y."""

    def pan(self, dx):
        """Shifts the X range shown by dx, keeping any zoom the user has
        applied (e.g. to scroll a plot along as data arrive)."""
        raise NotImplementedError

    @abstractmethod
    def draw(self, primitives):
        """Draws primitives in the panel (kept until clear_overlays)."""

    @abstractmethod
    def clear_overlays(self):
        """Removes primitives drawn with draw."""


class Series(ABC):
    """Points with vertical error bars and per-point symbols."""

    @abstractmethod
    def append(self, t, f, fe, symb):
        """Adds points. symb gives the symbol (style.Symbol) per point or one
        for all."""

    @abstractmethod
    def set_data(self, t, f, fe, symb):
        """Replaces all points."""

    @abstractmethod
    def trim(self, tmin):
        """Discards points with t < tmin."""
