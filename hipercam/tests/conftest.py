"""Settings shared by the whole test suite.

They keep the tests off the screen, and away from the user's own plot
server and stored command defaults:

``QT_QPA_PLATFORM=offscreen``
    Qt windows are never shown.

``MPLBACKEND=Agg``
    matplotlib draws without a display.

``HIPERCAM_PLOT_DIR``
    a new directory for the plot server's socket, key and log, so the tests
    start their own server rather than drawing in the user's.

``HIPERCAM_ENV``
    a new directory for the defaults that scripts store, so the tests
    neither read nor change the user's.

Values already set in the environment are overridden. Plot servers that the
tests start inherit the settings.
"""

import os
import shutil
import tempfile

import matplotlib

# AF_UNIX socket paths are limited to about 100 characters, and the plot
# client falls back to /tmp itself when its path is longer, so keep the
# directory short (tempfile's directory on macOS is long)
_short = "/tmp" if os.path.isdir("/tmp") else None
_dirs = {
    "HIPERCAM_PLOT_DIR": tempfile.mkdtemp(prefix="hcplot-", dir=_short),
    "HIPERCAM_ENV": tempfile.mkdtemp(prefix="hcenv-"),
}
os.environ.update(_dirs, QT_QPA_PLATFORM="offscreen", MPLBACKEND="Agg")

# pytest imports the hipercam package, and so matplotlib, before this file,
# because the tests are a sub-package of it. matplotlib reads MPLBACKEND
# only when imported, so set the backend directly as well.
matplotlib.use("Agg")


def pytest_unconfigure(config):
    for path in _dirs.values():
        shutil.rmtree(path, ignore_errors=True)
