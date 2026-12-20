"""
Pluggable plotting for hipercam.

Programs open a :class:`Figure` (a plot window or file) with
:func:`open_figure`, giving a PGPLOT-style device name, which keeps existing
reduce files and command lines valid:

=================  ============================================================
``1/xs``, ``/xs``  on-screen window '1' (``/xs`` is the same as ``1/xs``)
``/null``          no plotting at all
``f.png/png``      PNG hardcopy (``f.svg/svg`` for SVG)
``f.ps/cps``       PostScript (PGPLOT backend only)
=================  ============================================================

The backend is chosen by the 'backend' argument of :func:`open_figure`,
else by the environment variable ``HIPERCAM_PLOT_BACKEND``:

=============  ==============================================================
``auto``       the default: 'pyqtgraph' if pyqtgraph and Qt can be imported,
               otherwise 'pgplot' (with a warning)
``pyqtgraph``  windows drawn by the hipercam plot server (see
               :mod:`hipercam.plotting.qt`); files of type png and svg
``pgplot``     PGPLOT windows; files of type png and ps (needs trm.pgplot)
``null``       draws nothing, for tests
=============  ==============================================================

With ``auto``, files of other types than png and svg are drawn with PGPLOT.
``/null`` always uses the 'null' backend.

The backends are fixed: a new one implements the classes in
:mod:`hipercam.plotting.base` and is added to the table ``_BACKENDS`` here.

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
(:mod:`hipercam.plotting.qt`, :mod:`hipercam.plotting.backends`) and the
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

#: kinds of device name that mean "an on-screen window"
INTERACTIVE_KINDS = ("xs", "xw", "xwin", "xserve", "qt")

#: the backend 'auto' uses, and the one it falls back to if that cannot be
#: imported
DEFAULT_BACKEND = "pyqtgraph"
FALLBACK_BACKEND = "pgplot"

#: file types that 'auto' draws with DEFAULT_BACKEND; others go to
#: FALLBACK_BACKEND
DEFAULT_FILE_TYPES = ("png", "svg")

#: the backends, as "module:attribute" of their factories, which are imported
#: when first used. Each factory is called as factory(spec, name, kind,
#: width, height, title), with the keyword argument default_size=(width,
#: height) as well if open_figure was given it, where spec is the full device
#: name, (name, kind) are from :func:`parse_device`, width and height are in
#: inches (0 to let the backend choose) and title is a window title. It
#: returns a :class:`Figure`.
_BACKENDS = {
    "null": "hipercam.plotting.backends.null:open_null_figure",
    "pgplot": "hipercam.plotting.backends.pgplot_:open_pgplot_figure",
    "pyqtgraph": "hipercam.plotting.qt.client:open_qt_figure",
}


def _load_backend(name):
    module, attr = _BACKENDS[name].split(":")
    return getattr(importlib.import_module(module), attr)


def parse_device(spec):
    """Splits a PGPLOT-style device name into (name, kind), e.g. '1/xs' ->
    ('1', 'xs'), '/null' -> ('', 'null'), 'plot.png/png' -> ('plot.png', 'png').
    The kind is lower-cased. A name without a '/' is taken to be a kind."""
    spec = spec.strip()
    slash = spec.rfind("/")
    if slash < 0:
        return "", spec.lower()
    return spec[:slash].strip(), spec[slash + 1 :].strip().lower()


def open_figure(
    spec, width=0.0, height=0.0, title=None, backend=None, default_size=None
):
    """Opens a figure: a plot window, or a file written when it is closed.

    Arguments::

      spec : str
          PGPLOT-style device name, e.g. '1/xs', '/null', 'plot.png/png'

      width, height : float
          size in inches; 0 to let the backend choose. Both must be > 0 to
          have an effect.

      title : str | None
          window title

      backend : str | None
          'auto', 'pyqtgraph', 'pgplot' or 'null'; None for the environment
          variable HIPERCAM_PLOT_BACKEND, else 'auto'. '/null' always uses
          the 'null' backend.

      default_size : (float, float) | None
          (width, height) in inches for a new window if width and height
          are 0, to suit what will be plotted. Windows that are already
          open keep their size.

    Returns a :class:`Figure`.
    """
    name, kind = parse_device(spec)
    if kind == "null":
        backend = "null"
    backend = (backend or os.environ.get("HIPERCAM_PLOT_BACKEND", "") or "auto")
    backend = backend.strip().lower()
    if backend != "auto" and backend not in _BACKENDS:
        raise ValueError(
            f"unknown plotting backend '{backend}'; use one of auto, "
            f"{', '.join(sorted(_BACKENDS))}"
        )
    auto = backend == "auto"
    if auto:
        backend = (
            DEFAULT_BACKEND if kind in INTERACTIVE_KINDS or kind in DEFAULT_FILE_TYPES
            else FALLBACK_BACKEND
        )
    try:
        factory = _load_backend(backend)
    except ImportError as err:
        if not auto or backend == FALLBACK_BACKEND or kind == "svg":
            raise
        import warnings

        warnings.warn(
            f"could not use the '{backend}' plotting backend ({err}); "
            f"trying '{FALLBACK_BACKEND}'"
        )
        factory = _load_backend(FALLBACK_BACKEND)
    if not (width > 0 and height > 0):
        width = height = 0.0
    kwargs = {}
    if default_size is not None:
        kwargs["default_size"] = tuple(float(v) for v in default_size)
    return factory(spec, name, kind, float(width), float(height), title or "", **kwargs)
