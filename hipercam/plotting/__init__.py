"""
Pluggable plotting for hipercam.

Programs open plot devices with :func:`open_device` using PGPLOT-style
device names, which keeps existing reduce files and command lines valid:

=================  ============================================================
``1/xs``, ``/xs``  on-screen window '1' (``/xs`` is the same as ``1/xs``)
``/null``          no plotting at all
``f.png/png``      PNG hardcopy (``f.svg/svg`` for SVG)
``f.ps/cps``       PostScript (PGPLOT backend only)
=================  ============================================================

By default the 'pyqtgraph' backend is used (see :mod:`hipercam.plotting.qt`),
falling back to 'pgplot' if pyqtgraph or Qt cannot be imported. The backend
can be forced with the environment variable ``HIPERCAM_PLOT_BACKEND`` (e.g.
``pgplot``, ``pyqtgraph``) or the 'backend' argument of :func:`open_device`. Further backends can be added with
:func:`register_backend` or via the entry point group
``hipercam.plot_backends`` (each entry point should load a callable with the
signature of :func:`open_device`'s factories, see :func:`register_backend`).

Backends are imported only when first used, so importing this package does
not require PGPLOT or Qt.
"""

import importlib
import os

from .base import Device, ImagePanel, XYPanel, Series, PanelSpec
from .style import Params, Symbol, LineStyle
from . import primitives, overlays, scaling, layout
from .scaling import intensity_limits

__all__ = (
    "open_device",
    "parse_device",
    "register_backend",
    "available_backends",
    "backend_for",
    "Device",
    "ImagePanel",
    "XYPanel",
    "Series",
    "PanelSpec",
    "Params",
    "Symbol",
    "LineStyle",
    "intensity_limits",
)

#: kinds of device name that mean "an on-screen window"
INTERACTIVE_KINDS = ("xs", "xw", "xwin", "xserve", "qt")

#: backend used for on-screen windows unless overridden
DEFAULT_INTERACTIVE_BACKEND = "pyqtgraph"

#: backend used for png / svg files unless overridden
DEFAULT_HARDCOPY_BACKEND = "pyqtgraph"

#: backend tried if the default cannot be imported
FALLBACK_BACKEND = "pgplot"

# name -> factory or "module:attribute" string, loaded lazily
_BACKENDS = {
    "null": "hipercam.plotting.backends.null:open_null_device",
    "pgplot": "hipercam.plotting.backends.pgplot_:open_pgplot_device",
    "pyqtgraph": "hipercam.plotting.qt.client:open_qt_device",
}

ENTRY_POINT_GROUP = "hipercam.plot_backends"


def register_backend(name, factory):
    """Registers a plotting backend.

    'factory' is called as factory(spec, name, kind, width, height, title),
    with the keyword argument default_size=(width, height) as well if
    open_device was given it
    where spec is the full device name, (name, kind) are from
    :func:`parse_device`, width and height are in inches (0 to let the
    backend choose) and title is a window title. It must return a
    :class:`Device`. 'factory' may also be a "module:attribute" string to
    defer the import.
    """
    _BACKENDS[name] = factory


def _entry_point_backends():
    try:
        from importlib.metadata import entry_points
    except ImportError:  # pragma: no cover
        return {}
    try:
        eps = entry_points(group=ENTRY_POINT_GROUP)
    except TypeError:  # python < 3.10
        eps = entry_points().get(ENTRY_POINT_GROUP, [])
    return {ep.name: ep for ep in eps}


def available_backends():
    """Names of the registered backends (not all may be importable)."""
    return sorted(set(_BACKENDS) | set(_entry_point_backends()))


def _load_backend(name):
    if name not in _BACKENDS:
        eps = _entry_point_backends()
        if name not in eps:
            raise ValueError(
                f"unknown plotting backend '{name}'; known: {', '.join(available_backends())}"
            )
        _BACKENDS[name] = eps[name].load()
    factory = _BACKENDS[name]
    if isinstance(factory, str):
        module, attr = factory.split(":")
        factory = getattr(importlib.import_module(module), attr)
        _BACKENDS[name] = factory
    return factory


def parse_device(spec):
    """Splits a PGPLOT-style device name into (name, kind), e.g. '1/xs' ->
    ('1', 'xs'), '/null' -> ('', 'null'), 'plot.png/png' -> ('plot.png', 'png').
    The kind is lower-cased. A name without a '/' is taken to be a kind."""
    spec = spec.strip()
    slash = spec.rfind("/")
    if slash < 0:
        return "", spec.lower()
    return spec[:slash].strip(), spec[slash + 1 :].strip().lower()


def backend_for(kind):
    """Name of the backend to use for a device of the given kind."""
    if kind == "null":
        return "null"
    env = os.environ.get("HIPERCAM_PLOT_BACKEND", "").strip()
    if env:
        return env
    if kind in INTERACTIVE_KINDS:
        return DEFAULT_INTERACTIVE_BACKEND
    if kind == "svg":
        return "pyqtgraph"
    if kind == "png":
        return DEFAULT_HARDCOPY_BACKEND
    return "pgplot"


def open_device(
    spec, width=0.0, height=0.0, title=None, backend=None, default_size=None
):
    """Opens a plot device.

    Arguments::

      spec : str
          PGPLOT-style device name, e.g. '1/xs', '/null', 'plot.png/png'

      width, height : float
          size in inches; 0 to let the backend choose. Both must be > 0 to
          have an effect.

      title : str | None
          window title

      backend : str | None
          backend to use, overriding the automatic choice (except that
          '/null' devices always use the 'null' backend)

      default_size : (float, float) | None
          (width, height) in inches for a new window if width and height
          are 0, to suit what will be plotted. Windows that are already
          open keep their size.

    Returns a :class:`Device`.
    """
    name, kind = parse_device(spec)
    automatic = (backend is None or kind == "null") and not os.environ.get(
        "HIPERCAM_PLOT_BACKEND", ""
    ).strip()
    if backend is None or kind == "null":
        backend = backend_for(kind)
    try:
        factory = _load_backend(backend)
    except ImportError as err:
        if not automatic or backend == FALLBACK_BACKEND or kind == "svg":
            raise
        import warnings

        warnings.warn(
            f"could not use the '{backend}' plotting backend ({err}); "
            f"trying '{FALLBACK_BACKEND}'"
        )
        backend = FALLBACK_BACKEND
        factory = _load_backend(backend)
    if not (width > 0 and height > 0):
        width = height = 0.0
    kwargs = {}
    if default_size is not None:
        kwargs["default_size"] = tuple(float(v) for v in default_size)
    return factory(spec, name, kind, float(width), float(height), title or "", **kwargs)
