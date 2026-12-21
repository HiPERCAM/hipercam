"""
The client side of the pyqtgraph backend: Device / panel / series classes
that turn calls into protocol messages, and the transports that deliver
them.

On-screen windows are drawn by a separate plot-server process
(``python -m hipercam.plotting.qt.server``) which is started on demand and
keeps running after the program that started it has finished, so plots
persist and later programs re-use the same windows (as PGPLOT's /xs windows
did). Programs never import Qt for on-screen plots; messages are sent from
a background thread and images that the server has not yet drawn are
replaced by newer ones, so slow drawing never holds up a reduction.

Hardcopy devices (png, svg) are drawn in-process. Setting the environment
variable HIPERCAM_PLOT_INPROCESS=1 also draws on-screen windows in-process
(mainly for debugging); windows then close when the program ends, after
waiting for the user to close them unless HIPERCAM_PLOT_NOHOLD=1.

The server's socket, key and log files are kept in HIPERCAM_PLOT_DIR if
set, otherwise in $XDG_RUNTIME_DIR or the system temporary directory.
"""

import atexit
import dataclasses
import getpass
import itertools
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
import uuid
import warnings

import numpy as np

from ..base import Device, ImagePanel, Series, XYPanel
from ..cmaps import is_default, lut
from ..layout import grid_shape
from ..scaling import ccd_image
from .app import env_flag, exec_loop
from .protocol import PROTOCOL_VERSION, Outbox, recv_msg, send_msg, tune_connection

INTERACTIVE_KINDS = ("xs", "xw", "xwin", "xserve", "qt")
HARDCOPY_KINDS = ("png", "svg")


#
# Devices
#


class QtDevice(Device):
    """A window or file drawn by the pyqtgraph backend. All drawing is done
    by sending protocol messages (see protocol.py) through 'transport'."""

    def __init__(
        self, transport, name, title, width, height, hardcopy=None, default_size=None
    ):
        self.transport = transport
        # identifies this device's messages: a later device opened on the
        # same window takes it over, and messages from this one are dropped
        self.token = uuid.uuid4().hex
        self.hardcopy = hardcopy
        self.interactive = hardcopy is None
        # series ids, unique within the device
        self._sids = itertools.count()
        self._closed = False
        if hardcopy is not None:
            # make sure the file is written even if close() is not called
            atexit.register(self.close)
        self._send(
            "open", name, title, width, height, not self.interactive, default_size
        )

    def _send(self, op, *args):
        """Queues message 'op' for this device (every message but a few
        global ones carries the device's token after its name)."""
        self.transport.send((op, self.token) + args)

    def _call(self, op, *args):
        """As _send, but waits for and returns the reply (None if the plot
        server has gone)."""
        return self.transport.call((op, self.token) + args)

    @property
    def live_events(self):
        return self.interactive

    def image_panels(self, titles, nx, xlo, xhi, ylo, yhi, cmap=None):
        titles = list(titles)
        nx, ny = grid_shape(len(titles), nx)
        # no table means the server's default greyscale
        table = None if is_default(cmap) else lut(cmap)
        self._send("image_panels", titles, nx, ny, (xlo, xhi, ylo, yhi), table)
        return [QtImagePanel(self, n) for n in range(len(titles))]

    def cursor(self, x, y, panel=0):
        reply = self._call("cursor", panel, x, y, True)
        if reply is None:
            return (panel, x, y, "q")
        _, x, y, key, panel = reply
        return (panel, x, y, key)

    def events(self):
        if not self.interactive:
            return []
        reply = self._call("events")
        return [] if reply is None else [tuple(e) for e in reply[1]]

    def xy_panels(self, specs, xlabel=""):
        specs = [dataclasses.asdict(spec) for spec in specs]
        self._send("xy_panels", specs, xlabel)
        return [QtXYPanel(self, n) for n in range(len(specs))]

    def refresh(self):
        self.transport.refresh()

    def idle(self, seconds):
        self.transport.idle(seconds)

    def hold(self):
        if self.interactive:
            self.transport.hold()

    def close(self):
        if self._closed:
            return
        self._closed = True
        if self.hardcopy is not None:
            # a call, so that the file has been written when close returns
            self._call("save", self.hardcopy)
        self._send("close")
        self.transport.flush()


class QtImagePanel(ImagePanel):
    def __init__(self, device, pid):
        self.device = device
        self.pid = pid

    def _frame(self, image, vmin, vmax, clear, prims):
        # one message for images and overlays, so that the server can merge
        # them (see protocol.merge)
        self.device._send("frame", self.pid, image, vmin, vmax, clear, prims)

    def show_ccd(self, ccd, vmin, vmax):
        image = ccd_image(ccd, copy=self.device.transport.copies)
        self._frame(image, vmin, vmax, True, [])

    def draw(self, primitives):
        prims = list(primitives)
        if prims:
            self._frame(None, None, None, False, prims)

    def clear_overlays(self):
        self._frame(None, None, None, True, [])

    def cursor(self, x, y):
        reply = self.device._call("cursor", self.pid, x, y, False)
        if reply is None:
            return (x, y, "q")
        return tuple(reply[1:4])


class QtXYPanel(XYPanel):
    def __init__(self, device, pid):
        self.device = device
        self.pid = pid

    def series(self, dcol, ecol=None, ch=None):
        sid = next(self.device._sids)
        self.device._send("series", self.pid, sid, dcol, ecol, ch)
        return QtSeries(self.device, sid)

    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        self.device._send("limits", self.pid, x1, x2, y1, y2)

    def pan(self, dx):
        self.device._send("xpan", self.pid, float(dx))

    def draw(self, primitives):
        prims = list(primitives)
        if prims:
            self.device._send("xy_draw", self.pid, False, prims)

    def clear_overlays(self):
        self.device._send("xy_draw", self.pid, True, [])


def _arrays(t, f, fe, symb):
    """Light curve points as arrays of equal length, ready to send: 't' may
    be a scalar or an array, the others are broadcast to match it (copied,
    as broadcast_to returns read-only views)."""
    t = np.array(t, dtype=float, ndmin=1)
    n = len(t)
    return (
        t,
        np.array(np.broadcast_to(np.asarray(f, dtype=float), (n,))),
        np.array(np.broadcast_to(np.asarray(fe, dtype=float), (n,))),
        np.array(np.broadcast_to(np.asarray(symb), (n,)), dtype=np.int16),
    )


class QtSeries(Series):
    def __init__(self, device, sid):
        self.device = device
        self.sid = sid

    def append(self, t, f, fe, symb):
        self.device._send("append", self.sid, *_arrays(t, f, fe, symb))

    def set_data(self, t, f, fe, symb):
        self.device._send("set_data", self.sid, *_arrays(t, f, fe, symb))

    def trim(self, tmin):
        self.device._send("trim", self.sid, float(tmin))


#
# In-process transport
#


class InProcessTransport:
    """Draws in this process, handing messages straight to a Dispatcher.
    'hidden' is for hardcopy: windows are never shown on screen."""

    #: images are drawn immediately so need not be copied
    copies = False

    def __init__(self, hidden):
        from .app import get_app
        from .dispatch import Dispatcher

        self.hidden = hidden
        self._last_refresh = 0.0
        # hardcopy needs no display, unless windows will be shown too
        self.app = get_app(offscreen=hidden and not env_flag("HIPERCAM_PLOT_INPROCESS"))
        self.dispatcher = Dispatcher(hidden=hidden)

    def send(self, msg):
        self.dispatcher.handle(msg, lambda reply: None)

    def call(self, msg):
        from pyqtgraph.Qt import QtCore

        # most replies come at once, but a cursor's only once the user has
        # pressed a key: run a local event loop until then
        result = []
        loop = QtCore.QEventLoop()

        def reply(r):
            result.append(r)
            loop.quit()

        # bring the windows up to date first (e.g. so that key presses
        # reach the queue that "events" reads)
        self.refresh(True)
        self.dispatcher.handle(msg, reply)
        self.refresh(True)
        if not result:
            exec_loop(loop)
        return result[0]

    #: minimum interval between screen updates (seconds); quicker refreshes
    #: are deferred to the next refresh, idle or hold
    MIN_REFRESH = 0.02

    def refresh(self, force=False):
        now = time.monotonic()
        if force or self.hidden or now - self._last_refresh >= self.MIN_REFRESH:
            self._last_refresh = now
            self.dispatcher.flush()
            self.app.processEvents()

    def idle(self, seconds):
        self.refresh(True)
        end = time.monotonic() + seconds
        while time.monotonic() < end:
            time.sleep(min(0.02, max(0.0, end - time.monotonic())))
            self.app.processEvents()

    def flush(self, timeout=None):
        self.refresh(True)

    def sync(self):
        self.refresh(True)
        from pyqtgraph.Qt import QtCore

        # Layout requests posted during refresh can schedule further Qt events.
        self.app.sendPostedEvents(None, QtCore.QEvent.Type.LayoutRequest)
        self.app.processEvents()
        return ("sync",)

    def hold(self):
        if self.hidden or env_flag("HIPERCAM_PLOT_NOHOLD"):
            return
        self.refresh(True)
        if not self.dispatcher.visible_windows():
            return
        from pyqtgraph.Qt import QtCore

        from .app import allow_interrupts

        print("Close the plot windows (or hit ctrl-C) to finish.")
        keep = allow_interrupts(self.app)
        # quit once the user has closed every window
        check = QtCore.QTimer()
        check.timeout.connect(
            lambda: None if self.dispatcher.visible_windows() else self.app.quit()
        )
        check.start(200)
        exec_loop(self.app)
        check.stop()
        keep.stop()


#: one in-process transport each for hidden (hardcopy) and on-screen windows
_inprocess = {}


def inprocess_transport(hidden):
    if hidden not in _inprocess:
        _inprocess[hidden] = InProcessTransport(hidden)
    return _inprocess[hidden]


#
# Socket transport and plot server management
#


def _safe(text):
    return re.sub(r"[^A-Za-z0-9._-]", "_", text)


def server_files():
    """(address, family, keyfile, logfile) of the plot server for this user
    and display."""
    try:
        user = _safe(getpass.getuser())
    except Exception:
        user = str(os.getuid()) if hasattr(os, "getuid") else "user"

    # one server per X11 / Wayland display, so that windows open on the
    # display of the program that plots
    if sys.platform in ("darwin", "win32"):
        display = "local"
    else:
        display = _safe(
            os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY") or "local"
        )

    base = (
        os.environ.get("HIPERCAM_PLOT_DIR")
        or os.environ.get("XDG_RUNTIME_DIR")
        or tempfile.gettempdir()
    )
    stem = os.path.join(base, f"hipercam-plot-{user}-{display}")
    if sys.platform == "win32":
        address, family = rf"\\.\pipe\hipercam-plot-{user}", "AF_PIPE"
    else:
        address, family = stem + ".sock", "AF_UNIX"
        if len(address) > 100:
            # AF_UNIX paths are limited to ~104 characters
            stem = os.path.join("/tmp", f"hipercam-plot-{user}-{display}")
            address = stem + ".sock"
    return address, family, stem + ".key", stem + ".log"


def read_or_make_key(keyfile):
    """Returns the authentication key shared by the server and its clients,
    creating it (readable only by the user) if need be."""
    try:
        fd = os.open(keyfile, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    except FileExistsError:
        pass
    else:
        with os.fdopen(fd, "wb") as fout:
            fout.write(os.urandom(32))
    with open(keyfile, "rb") as fin:
        return fin.read()


def spawn_server(address, keyfile, logfile):
    """Starts a plot server in a new session so that it outlives us and is
    not hit by ctrl-C typed in our terminal."""
    import hipercam

    env = dict(os.environ)
    root = os.path.dirname(os.path.dirname(os.path.abspath(hipercam.__file__)))
    env["PYTHONPATH"] = os.pathsep.join(
        [root] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p]
    )
    cmd = [
        sys.executable,
        "-m",
        "hipercam.plotting.qt.server",
        "--address",
        address,
        "--keyfile",
        keyfile,
    ]
    kwargs = {}
    if sys.platform == "win32":
        kwargs["creationflags"] = (
            subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP
        )
    else:
        kwargs["start_new_session"] = True
    fd = os.open(logfile, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
    with os.fdopen(fd, "ab") as log:
        return subprocess.Popen(
            cmd,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=env,
            close_fds=True,
            **kwargs,
        )


class SocketTransport:
    """Sends messages to the plot server from a background thread. If the
    server cannot be reached or dies, plotting is switched off with a
    warning; the calling program carries on."""

    #: images may be sent after show_ccd returns, so must be copied
    copies = True

    def __init__(self, timeout=20.0):
        from multiprocessing.connection import Client

        address, family, keyfile, logfile = server_files()
        self.logfile = logfile
        self.alive = False
        self._warned = False
        self.outbox = Outbox()
        self._call_lock = threading.Lock()

        key = read_or_make_key(keyfile)
        conn = None
        spawned = None
        deadline = time.monotonic() + timeout
        # connect, starting a server if there is none (or only an
        # incompatible one), and retrying while it starts up
        while conn is None:
            try:
                conn = Client(address, family=family, authkey=key)
            except (OSError, EOFError):
                if not spawned:
                    if family == "AF_UNIX" and os.path.exists(address):
                        # stale socket of a server that has died
                        try:
                            os.unlink(address)
                        except OSError:
                            pass
                    logstart = (
                        os.path.getsize(logfile) if os.path.exists(logfile) else 0
                    )
                    spawned = spawn_server(address, keyfile, logfile)
                elif spawned.poll() is not None:
                    # the server died on startup (e.g. Qt could not load
                    # a platform plugin): say why at once
                    with open(logfile, errors="replace") as fin:
                        fin.seek(logstart)
                        why = fin.read().strip()
                    raise RuntimeError(
                        "the hipercam plot server failed to start"
                        + (f":\n{why}" if why else f"; see {logfile}")
                    )
                if time.monotonic() > deadline:
                    raise RuntimeError(
                        f"could not start the hipercam plot server; see {logfile}"
                    )
                time.sleep(0.1)
                continue

            tune_connection(conn)
            self.conn = conn
            send_msg(conn, ("hello", PROTOCOL_VERSION))
            if recv_msg(conn)[0] != "ok":
                # an incompatible server (e.g. from an older hipercam) is
                # running: ask it to stop and start our own
                send_msg(conn, ("shutdown",))
                conn.close()
                conn = None
                if spawned:
                    raise RuntimeError("plot server version mismatch")
                # wait for it to go
                for _ in range(50):
                    if family == "AF_UNIX" and not os.path.exists(address):
                        break
                    time.sleep(0.1)

        self.alive = True
        self._sender = threading.Thread(target=self._send_loop, daemon=True)
        self._sender.start()
        atexit.register(self.flush, 30.0)

    def _dead(self, err):
        self.alive = False
        if not self._warned:
            self._warned = True
            warnings.warn(
                f"lost contact with the hipercam plot server ({err!r}); plotting "
                f"switched off. Server log: {self.logfile}"
            )

    def _send_loop(self):
        """Sends queued messages (in the background thread). Messages queued
        while one is being sent can be merged (see protocol.Outbox), so a
        slow connection skips images rather than falling behind."""
        while True:
            _, msg = self.outbox.get()
            try:
                if self.alive:
                    send_msg(self.conn, msg)
            except (OSError, EOFError, ValueError) as err:
                self._dead(err)
            finally:
                self.outbox.done()

    def send(self, msg):
        if self.alive:
            self.outbox.put(msg)

    def call(self, msg):
        """Sends a message after everything already queued, and waits for the
        reply. Returns None if the server has gone."""
        # the lock pairs each reply with its call if several threads call
        with self._call_lock:
            if not self.alive:
                return None
            self.outbox.put(msg)
            try:
                return recv_msg(self.conn)
            except (OSError, EOFError) as err:
                self._dead(err)
                return None

    def refresh(self):
        # drawing happens in the server
        pass

    def idle(self, seconds):
        if seconds > 0:
            time.sleep(seconds)

    def hold(self):
        # windows live on in the server
        pass

    def flush(self, timeout=None):
        """Waits until everything queued has been sent."""
        self.outbox.wait_empty(timeout)

    def sync(self):
        """Waits until the server has drawn everything sent so far."""
        return self.call(("sync",))


def stop_server(timeout=10.0):
    """Asks the plot server (if any) to exit. Returns True if one was
    running."""
    from multiprocessing.connection import Client

    address, family, keyfile, logfile = server_files()
    if not os.path.exists(keyfile):
        return False
    try:
        conn = Client(address, family=family, authkey=read_or_make_key(keyfile))
    except (OSError, EOFError):
        return False
    send_msg(conn, ("shutdown",))
    conn.close()
    deadline = time.monotonic() + timeout
    while family == "AF_UNIX" and os.path.exists(address):
        if time.monotonic() > deadline:
            break
        time.sleep(0.1)
    return True


_socket = None


def socket_transport():
    """The connection to the plot server, shared by all devices (re-made if
    the server has gone)."""
    global _socket
    if _socket is None or not _socket.alive:
        _socket = SocketTransport()
    return _socket


def open_qt_device(spec, name, kind, width, height, title, default_size=None):
    """Factory for the 'pyqtgraph' backend (see hipercam.plotting)."""
    if kind in HARDCOPY_KINDS:
        path = os.path.abspath(name or f"hipercam.{kind}")
        if not path.lower().endswith("." + kind):
            path += "." + kind
        return QtDevice(
            inprocess_transport(True), path, title, width, height, path, default_size
        )

    if kind in INTERACTIVE_KINDS:
        if env_flag("HIPERCAM_PLOT_INPROCESS"):
            transport = inprocess_transport(False)
        else:
            transport = socket_transport()
        return QtDevice(
            transport, name or "1", title, width, height, default_size=default_size
        )

    raise ValueError(
        f"the pyqtgraph plotting backend cannot handle device '{spec}'; use e.g."
        f" '1/xs' for a window or 'plot.png/png' or 'plot.svg/svg' for a file"
    )
