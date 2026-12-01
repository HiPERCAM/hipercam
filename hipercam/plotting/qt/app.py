"""
Creation and configuration of the Qt application used by the pyqtgraph
backend.

Performance options (environment variables):

  HIPERCAM_PLOT_OPENGL      '1' / '0' to force OpenGL rendering on / off.
                            By default it is on, except on macOS (where
                            OpenGL runs on top of Metal and measured slower
                            than Qt's raster drawing), over SSH (OpenGL via
                            X forwarding is often slow or broken) and on the
                            offscreen platform.
  HIPERCAM_PLOT_VSYNC       '1' to keep vsync (default off, for speed; the
                            macOS compositor syncs to the display regardless).
  HIPERCAM_PLOT_EXPERIMENTAL '1' to use pyqtgraph's experimental raw OpenGL
                            curve drawing (faster, but ignores line widths).
"""

import os
import signal
import sys

__all__ = ("get_app", "use_opengl", "headless")


def _flag(name, default):
    value = os.environ.get(name, "").strip().lower()
    if value in ("1", "yes", "true", "on"):
        return True
    if value in ("0", "no", "false", "off"):
        return False
    return default


def headless():
    """True if there is no display to show windows on (Linux/BSD without X11
    or Wayland)."""
    if sys.platform.startswith("linux") or "bsd" in sys.platform:
        return not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))
    return False


def use_opengl():
    """Whether to render plot windows with OpenGL."""
    platform = os.environ.get("QT_QPA_PLATFORM", "")
    default = not (
        sys.platform == "darwin"
        or os.environ.get("SSH_CONNECTION")
        or os.environ.get("SSH_CLIENT")
        or platform in ("offscreen", "minimal")
        or headless()
    )
    return _flag("HIPERCAM_PLOT_OPENGL", default)


_app = None


def get_app(offscreen=False):
    """Returns the QApplication, creating and configuring it if need be.
    'offscreen' selects Qt's offscreen platform if no application exists
    yet and no platform has been chosen (for hardcopy without a display)."""
    global _app
    if _app is not None:
        return _app

    if (offscreen or headless()) and "QT_QPA_PLATFORM" not in os.environ:
        os.environ["QT_QPA_PLATFORM"] = "offscreen"

    from pyqtgraph.Qt import QtGui, QtWidgets

    app = QtWidgets.QApplication.instance()
    if app is None:
        if not _flag("HIPERCAM_PLOT_VSYNC", False):
            # must be set before the application is created
            fmt = QtGui.QSurfaceFormat.defaultFormat()
            fmt.setSwapInterval(0)
            QtGui.QSurfaceFormat.setDefaultFormat(fmt)

    import pyqtgraph as pg

    try:
        import numba  # noqa: F401

        have_numba = True
    except Exception:
        have_numba = False

    pg.setConfigOptions(
        antialias=False,
        imageAxisOrder="row-major",
        background="w",
        foreground="k",
        useNumba=have_numba,
        enableExperimental=_flag("HIPERCAM_PLOT_EXPERIMENTAL", False),
    )

    if app is None:
        app = pg.mkQApp("hipercam")
    _app = app
    return app


def allow_interrupts(app):
    """Lets Ctrl-C stop a Qt event loop: Python only handles signals when
    the interpreter runs, so a timer wakes it regularly."""
    from pyqtgraph.Qt import QtCore

    signal.signal(signal.SIGINT, lambda *args: app.quit())
    timer = QtCore.QTimer()
    timer.timeout.connect(lambda: None)
    timer.start(200)
    return timer
