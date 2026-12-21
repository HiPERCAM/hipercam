"""
Pluggable plotting for hipercam.

Programs open a :class:`Figure` with :func:`open_figure`: either an
on-screen window, identified by its title, so that a program run again
finds its own windows, or a file, written when the figure is closed. A
program that plots nothing opens no figure.

The backend is chosen by the 'backend' argument of :func:`open_figure`,
else by the environment variable ``HIPERCAM_PLOT_BACKEND``:

==============  =============================================================
``auto``        the default: 'pyqtgraph' if pyqtgraph and Qt can be
                imported, otherwise 'matplotlib' (with a warning)
``pyqtgraph``   windows drawn by the hipercam plot server (see
                :mod:`hipercam.plotting.qt`); files of type png and svg
``matplotlib``  matplotlib windows (see :mod:`hipercam.plotting.mpl.backend`);
                files of any type matplotlib can write (png, pdf, svg, ps ...)
``pgplot``      PGPLOT windows; files of type png and ps (needs trm.pgplot)
``null``        draws nothing, for tests
==============  =============================================================

With ``auto``, files of other types than png and svg are drawn with
matplotlib. ``qt``, ``mpl`` and ``pgp`` are short for ``pyqtgraph``,
``matplotlib`` and ``pgplot``.

Backends are imported only when first used, so importing this package does
not require PGPLOT or Qt.

Public API
----------

What is listed in ``__all__``: :func:`open_figure`, the classes
:class:`Figure`, :class:`ImagePanel`, :class:`XYPanel`, :class:`Series`
and :class:`PanelSpec`, :func:`intensity_limits`, the style settings
(:data:`Params`, :class:`Symbol`, :class:`LineStyle`), and the modules
:mod:`~hipercam.plotting.cmaps` (colour maps),
:mod:`~hipercam.plotting.overlays` (apertures and defects as drawing
primitives), :mod:`~hipercam.plotting.primitives`,
:mod:`~hipercam.plotting.scaling` and :mod:`~hipercam.plotting.style`.

Everything else is internal and may change in any release: the backends
(:mod:`hipercam.plotting.qt`, :mod:`hipercam.plotting.mpl.backend`,
:mod:`hipercam.plotting.backends`) and the
helper modules ``base``, ``buffers`` and ``layout``.
"""

import importlib
import os

from .base import Figure, ImagePanel, XYPanel, Series, PanelSpec
from .style import Params, Symbol, LineStyle
from . import cmaps, overlays, primitives, scaling, style
from .scaling import intensity_limits

__all__ = (
    "open_figure",
    "Figure",
    "ImagePanel",
    "XYPanel",
    "Series",
    "PanelSpec",
    "intensity_limits",
    "Params",
    "Symbol",
    "LineStyle",
    "cmaps",
    "overlays",
    "primitives",
    "scaling",
    "style",
)

#: the backends, as "module:factory" strings, loaded when first used. Each
#: factory is called as factory(title, geometry, plotfile, default_size),
#: with geometry (width, height, xpos, ypos) as open_figure gives it after
#: tidying (width and height 0 for the backend's choice, positions None),
#: and returns a Figure.
_BACKENDS = {
    "null": "hipercam.plotting.backends.null:open_null_figure",
    "pgplot": "hipercam.plotting.backends.pgplot_:open_pgplot_figure",
    "pyqtgraph": "hipercam.plotting.qt.client:open_qt_figure",
    "matplotlib": "hipercam.plotting.mpl.backend:open_mpl_figure",
}

#: short names for the backends
_ALIASES = {"qt": "pyqtgraph", "mpl": "matplotlib", "pgp": "pgplot"}

#: the backend 'auto' uses, and the one it falls back to if that cannot be
#: imported
DEFAULT_BACKEND = "pyqtgraph"
FALLBACK_BACKEND = "matplotlib"

#: file types that 'auto' draws with DEFAULT_BACKEND; others go to
#: FALLBACK_BACKEND
DEFAULT_FILE_TYPES = ("png", "svg")


def _load_backend(name):
    module, attr = _BACKENDS[name].split(":")
    return getattr(importlib.import_module(module), attr)


def file_type(plotfile):
    """The type of a plot file: its extension, in lower case."""
    ext = os.path.splitext(plotfile)[1][1:].lower()
    if not ext:
        raise ValueError(f"plot file '{plotfile}' needs an extension to give its type")
    return ext


def open_figure(title, geometry=None, plotfile=None, backend=None, default_size=None):
    """Opens a figure: an on-screen window, or a file written when the figure
    is closed.

    Arguments::

      title : str
          title of the window. It also identifies the window: a figure
          opened with the title of a window that is still open takes it
          over (with the pyqtgraph backend, whose windows outlive the
          programs that drew them).

      geometry : tuple | None
          (width, height) or (width, height, xpos, ypos) of a new window:
          width and height in inches, either one 0 or None to let the
          backend choose; the position of its top-left corner in screen
          pixels, either one None to leave it to the window manager. None
          for all of these. A window that is already open (with the
          pyqtgraph backend) keeps its size and position, which the user
          may have changed since. See :mod:`hipercam.plotting.memory`.

      plotfile : str | None
          file to write instead of showing a window, its type given by its
          extension (e.g. 'plot.png')

      backend : str | None
          'auto', 'pyqtgraph' (or 'qt'), 'matplotlib' (or 'mpl'), 'pgplot'
          (or 'pgp') or 'null'; None for the environment variable
          HIPERCAM_PLOT_BACKEND, else 'auto'

      default_size : (float, float) | None
          (width, height) in inches for a new window if geometry gives no
          size, to suit what will be plotted. Windows that are already open
          keep their size.

    Returns a :class:`Figure`.
    """
    if not title:
        raise ValueError("a figure needs a title")
    name = (backend or os.environ.get("HIPERCAM_PLOT_BACKEND", "") or "auto")
    name = name.strip().lower()
    name = _ALIASES.get(name, name)
    if name != "auto" and name not in _BACKENDS:
        short = {full: alias for alias, full in _ALIASES.items()}
        names = [f"{n} ({short[n]})" if n in short else n for n in sorted(_BACKENDS)]
        raise ValueError(
            f"unknown plotting backend '{name}'; use one of auto, {', '.join(names)}"
        )
    ftype = None if plotfile is None else file_type(plotfile)
    auto = name == "auto"
    if auto:
        name = (
            DEFAULT_BACKEND if ftype is None or ftype in DEFAULT_FILE_TYPES
            else FALLBACK_BACKEND
        )
    try:
        factory = _load_backend(name)
    except ImportError as err:
        if not auto or name == FALLBACK_BACKEND:
            raise
        import warnings

        warnings.warn(
            f"could not use the '{name}' plotting backend ({err}); "
            f"trying '{FALLBACK_BACKEND}'"
        )
        factory = _load_backend(FALLBACK_BACKEND)

    geometry = tuple(geometry or ())
    if len(geometry) not in (0, 2, 4):
        raise ValueError(f"geometry = {geometry!r}: give (width, height[, xpos, ypos])")
    width, height, xpos, ypos = geometry + (None,) * (4 - len(geometry))
    width, height = float(width or 0), float(height or 0)
    if not (width > 0 and height > 0):
        width = height = 0.0
    if xpos is None or ypos is None:
        xpos = ypos = None
    else:
        xpos, ypos = int(xpos), int(ypos)
    if default_size is not None:
        default_size = tuple(float(v) for v in default_size)
    return factory(title, (width, height, xpos, ypos), plotfile, default_size)
