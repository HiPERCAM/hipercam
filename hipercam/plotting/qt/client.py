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
import pickle
import re
import subprocess
import sys
import tempfile
import threading
import time
import uuid
import warnings

import numpy as np

from ..base import Device, ImagePanel, XYPanel, Series
from ..cmaps import is_default, lut
from ..layout import grid_shape
from ..scaling import ccd_image
from .protocol import PROTOCOL_VERSION, Outbox, tune_connection

INTERACTIVE_KINDS = ("xs", "xw", "xwin", "xserve", "qt")
HARDCOPY_KINDS = ("png", "svg")


#
# Devices
#


class QtDevice(Device):
    def __init__(
        self, transport, name, title, width, height, hardcopy=None, default_size=None
    ):
        self.transport = transport
        self.token = uuid.uuid4().hex
        self.hardcopy = hardcopy
        self.interactive = hardcopy is None
        self._sids = itertools.count()
        self._closed = False
        if hardcopy is not None:
            # make sure the file is written even if close() is not called
            atexit.register(self.close)
        transport.send(
            (
                "open", self.token, name, title, width, height, hardcopy is not None,
                default_size,
            )
        )

    def send(self, msg):
        self.transport.send(msg)

    @property
    def live_events(self):
        return self.interactive

    def image_panels(self, titles, nx, xlo, xhi, ylo, yhi, cmap=None):
        titles = list(titles)
        nx, ny = grid_shape(len(titles), nx)
        table = None if is_default(cmap) else lut(cmap)
        self.send(
            ("image_panels", self.token, titles, nx, ny, (xlo, xhi, ylo, yhi), table)
        )
        return [QtImagePanel(self, n) for n in range(len(titles))]

    def cursor(self, x, y, panel=0):
        reply = self.transport.call(("cursor", self.token, panel, x, y, True))
        if reply is None:
            return (panel, x, y, "q")
        _, x, y, key, panel = reply
        return (panel, x, y, key)

    def events(self):
        if not self.interactive:
            return []
        reply = self.transport.call(("events", self.token))
        return [] if reply is None else [tuple(e) for e in reply[1]]

    def xy_panels(self, specs, xlabel=""):
        specs = [dataclasses.asdict(spec) for spec in specs]
        self.send(("xy_panels", self.token, specs, xlabel))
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
            self.transport.call(("save", self.token, self.hardcopy))
        self.send(("close", self.token))
        self.transport.flush()


class QtImagePanel(ImagePanel):
    def __init__(self, device, pid):
        self.device = device
        self.pid = pid

    def _frame(self, image, vmin, vmax, clear, prims):
        dev = self.device
        dev.send(("frame", dev.token, self.pid, image, vmin, vmax, clear, prims))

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
        dev = self.device
        reply = dev.transport.call(("cursor", dev.token, self.pid, x, y, False))
        if reply is None:
            return (x, y, "q")
        return tuple(reply[1:4])


class QtXYPanel(XYPanel):
    def __init__(self, device, pid):
        self.device = device
        self.pid = pid

    def series(self, dcol, ecol=None, ch=None):
        dev = self.device
        sid = next(dev._sids)
        dev.send(("series", dev.token, self.pid, sid, dcol, ecol, ch))
        return QtSeries(dev, sid)

    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        dev = self.device
        dev.send(("limits", dev.token, self.pid, x1, x2, y1, y2))

    def pan(self, dx):
        dev = self.device
        dev.send(("xpan", dev.token, self.pid, float(dx)))

    def draw(self, primitives):
        prims = list(primitives)
        if prims:
            dev = self.device
            dev.send(("xy_draw", dev.token, self.pid, False, prims))

    def clear_overlays(self):
        dev = self.device
        dev.send(("xy_draw", dev.token, self.pid, True, []))


def _arrays(t, f, fe, symb):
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
        dev = self.device
        dev.send(("append", dev.token, self.sid) + _arrays(t, f, fe, symb))

    def set_data(self, t, f, fe, symb):
        dev = self.device
        dev.send(("set_data", dev.token, self.sid) + _arrays(t, f, fe, symb))

    def trim(self, tmin):
        dev = self.device
        dev.send(("trim", dev.token, self.sid, float(tmin)))


#
# In-process transport
#


def _exec(obj):
    """Runs a Qt event loop (exec_ in older bindings)."""
    run = getattr(obj, "exec", None) or obj.exec_
    return run()



class InProcessTransport:
    """Draws in this process. 'hidden' is for hardcopy: windows are never
    shown on screen."""

    #: images are drawn immediately so need not be copied
    copies = False

    def __init__(self, hidden):
        from .app import get_app
        from .dispatch import Dispatcher

        self.hidden = hidden
        self._last_refresh = 0.0
        # hardcopy needs no display, unless windows will be shown too
        self.app = get_app(offscreen=hidden and not _flag("HIPERCAM_PLOT_INPROCESS"))
        self.dispatcher = Dispatcher(hidden=hidden)

    def send(self, msg):
        self.dispatcher.handle(msg, lambda reply: None)

    def call(self, msg):
        from pyqtgraph.Qt import QtCore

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
            _exec(loop)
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
        return ("sync",)

    def hold(self):
        if self.hidden or os.environ.get("HIPERCAM_PLOT_NOHOLD"):
            return
        self.refresh(True)
        if not self.dispatcher.visible_windows():
            return
        from pyqtgraph.Qt import QtCore
        from .app import allow_interrupts

        print("Close the plot windows (or hit ctrl-C) to finish.")
        keep = allow_interrupts(self.app)
        check = QtCore.QTimer()
        check.timeout.connect(
            lambda: None if self.dispatcher.visible_windows() else self.app.quit()
        )
        check.start(200)
        _exec(self.app)
        check.stop()
        keep.stop()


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

    if sys.platform == "darwin" or sys.platform == "win32":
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
        sys.executable, "-m", "hipercam.plotting.qt.server",
        "--address", address, "--keyfile", keyfile,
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
        subprocess.Popen(
            cmd, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
            env=env, close_fds=True, **kwargs,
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
        spawned = False
        deadline = time.monotonic() + timeout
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
                    spawn_server(address, keyfile, logfile)
                    spawned = True
                if time.monotonic() > deadline:
                    raise RuntimeError(
                        f"could not start the hipercam plot server; see {logfile}"
                    )
                time.sleep(0.1)
                continue

            tune_connection(conn)
            self.conn = conn
            reply = self._exchange(("hello", PROTOCOL_VERSION))
            if reply[0] != "ok":
                # an incompatible server (e.g. from an older hipercam) is
                # running: ask it to stop and start our own
                conn.send_bytes(pickle.dumps(("shutdown",)))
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

    def _exchange(self, msg):
        self.conn.send_bytes(pickle.dumps(msg, protocol=pickle.HIGHEST_PROTOCOL))
        return pickle.loads(self.conn.recv_bytes())

    def _dead(self, err):
        self.alive = False
        if not self._warned:
            self._warned = True
            warnings.warn(
                f"lost contact with the hipercam plot server ({err!r}); plotting "
                f"switched off. Server log: {self.logfile}"
            )

    def _send_loop(self):
        while True:
            item = self.outbox.get()
            try:
                if self.alive:
                    self.conn.send_bytes(
                        pickle.dumps(item[1], protocol=pickle.HIGHEST_PROTOCOL)
                    )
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
        with self._call_lock:
            if not self.alive:
                return None
            self.outbox.put(msg)
            try:
                return pickle.loads(self.conn.recv_bytes())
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
    with open(keyfile, "rb") as fin:
        key = fin.read()
    try:
        conn = Client(address, family=family, authkey=key)
    except (OSError, EOFError):
        return False
    conn.send_bytes(pickle.dumps(("shutdown",)))
    conn.close()
    deadline = time.monotonic() + timeout
    while family == "AF_UNIX" and os.path.exists(address):
        if time.monotonic() > deadline:
            break
        time.sleep(0.1)
    return True


_socket = None


def socket_transport():
    global _socket
    if _socket is None or not _socket.alive:
        _socket = SocketTransport()
    return _socket


def _flag(name):
    return os.environ.get(name, "").strip().lower() in ("1", "yes", "true", "on")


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
        if _flag("HIPERCAM_PLOT_INPROCESS"):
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
