"""
The client side of the pyqtgraph backend: Figure / panel / series classes
that turn calls into protocol messages, and the transports that deliver
them.

On-screen windows are drawn by a separate plot-server process
(``python -m hipercam.plotting.qt.server``) which is started on demand and
keeps running after the program that started it has finished, so plots
persist and later programs re-use the same windows (as PGPLOT's /xs windows
did). Programs never import Qt for on-screen plots; messages are sent from
a background thread and images that the server has not yet drawn are
replaced by newer ones, so slow drawing never holds up a reduction.

Figures written to files (png, svg) are drawn in-process. Setting INPROCESS (below)
to True also draws on-screen windows in-process, for tests and debugging;
windows then close when the program ends, after waiting for the user to
close any that are on screen.

The server's socket, key and log files are kept in HIPERCAM_PLOT_DIR if
set, otherwise in $XDG_RUNTIME_DIR or the system temporary directory.
"""

import atexit
import dataclasses
import getpass
import itertools
import os
import queue
import re
import subprocess
import sys
import tempfile
import threading
import time
import uuid
import warnings

import numpy as np

from ..base import Figure, ImagePanel, Series, XYPanel
from ..cmaps import is_default, lut
from ..layout import grid_shape
from ..scaling import CcdImage, WindowImage, ccd_levels
from .app import exec_loop
from .protocol import (
    NOTICES, PROTOCOL_VERSION, Outbox, recv_msg, send_msg, tune_connection,
)

#: file types that the pyqtgraph backend can write
FILE_TYPES = ("png", "svg")

# draw on-screen windows in this process rather than in the plot server
# (for tests and debugging; read when each figure is opened)
INPROCESS = False


#
# Figures
#


class QtFigure(Figure):
    """A window or file drawn by the pyqtgraph backend. All drawing is done
    by sending protocol messages (see protocol.py) through 'transport'."""

    def __init__(
        self, transport, name, title, geometry, hardcopy=None, default_size=None
    ):
        self.transport = transport
        # identifies this figure's messages: a later figure opened on the
        # same window takes it over, and messages from this one are dropped
        self.token = uuid.uuid4().hex
        self.hardcopy = hardcopy
        self.interactive = hardcopy is None
        # series ids, unique within the figure
        self._sids = itertools.count()
        self._closed = False
        # set when the user closes the window, with its geometry then
        self._window_closed = False
        self._closed_geometry = None
        self._image_panels = []
        self._finished = False
        if hardcopy is not None:
            # make sure the file is written even if close() is not called
            atexit.register(self.close)
        else:
            # hear about the scale of image panels (see QtImagePanel) and the
            # window being closed, and leave full-resolution images behind
            # when the program ends, as the windows outlive it
            transport.add_listener(self.token, self._on_notice)
            atexit.register(self._full_resolution)
        self._send("open", name, title, tuple(geometry), not self.interactive, default_size)

    def _send(self, op, *args):
        """Queues message 'op' for this figure (every message but a few
        global ones carries the figure's token after its name)."""
        self.transport.send((op, self.token) + args)

    def _call(self, op, *args):
        """As _send, but waits for and returns the reply (None if the plot
        server has gone)."""
        return self.transport.call((op, self.token) + args)

    @property
    def live_events(self):
        return self.interactive

    @property
    def is_open(self):
        return not (self._closed or self._window_closed)

    def geometry(self):
        if self._window_closed:
            return self._closed_geometry
        if self._closed or not self.interactive:
            return None
        reply = self._call("geometry")
        return None if reply is None or reply[1] is None else tuple(reply[1])

    def image_panels(self, titles, nx, region, cmap=None):
        titles = list(titles)
        nx, ny = grid_shape(len(titles), nx)
        # no table means the server's default greyscale
        table = None if is_default(cmap) else lut(cmap)
        self._send("image_panels", titles, nx, ny, tuple(region), table)
        self._image_panels = [QtImagePanel(self, n) for n in range(len(titles))]
        return list(self._image_panels)

    def _on_notice(self, op, *args):
        """Called (from the transport's reader thread) with the messages the
        server sends unprompted: the scale of an image panel, or the window
        having been closed (see protocol.py)."""
        if op == "view":
            pid, ux, uy = args
            panels = self._image_panels
            if 0 <= pid < len(panels):
                panels[pid].set_scale(ux, uy)
        elif op == "closed":
            (geometry,) = args
            self._closed_geometry = None if geometry is None else tuple(geometry)
            self._window_closed = True

    def _full_resolution(self):
        """Sends the last image of each panel at full resolution if it was
        sent sampled, so that zooming in on it later still shows every
        pixel, and stops listening for scales."""
        if self._finished:
            return
        self._finished = True
        self.transport.remove_listener(self.token)
        for panel in self._image_panels:
            panel.set_scale(None, None)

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
        else:
            self._full_resolution()
        self._send("close")
        self.transport.flush()


def sample_image(image, ux, uy):
    """Samples a CcdImage to suit a panel showing ux, uy data units per
    device pixel in x and y: every n-th pixel, n chosen as the server's
    FastImageItem does, so that the server draws the same pixels as it would
    from the whole image. Returns the sampled image and the sampling steps
    used, ((sy, sx), ...) by window; the image itself (not a copy) if no
    sampling is needed, as when ux or uy is None."""
    if ux is None or uy is None:
        return image, None
    windows, steps = [], []
    for wimg in image.windows:
        ny, nx = wimg.data.shape
        left, right, bottom, top = wimg.extent
        # data pixels per device pixel = data units per device pixel / data
        # units per data pixel
        sx = max(1, int(ux * nx / (right - left))) if right != left else 1
        sy = max(1, int(uy * ny / (top - bottom))) if top != bottom else 1
        steps.append((sy, sx))
        data = wimg.data
        if sx > 1 or sy > 1:
            data = np.ascontiguousarray(data[::sy, ::sx])
        windows.append(WindowImage(wimg.label, data, wimg.extent))
    if all(step == (1, 1) for step in steps):
        return image, None
    return CcdImage(tuple(windows), image.nxtot, image.nytot), tuple(steps)


class QtImagePanel(ImagePanel):
    """Sends images to the plot server. Once the server has said what scale
    the panel is shown at (see protocol.py), images are sent sampled to
    about the resolution of the screen; the latest one is kept at full
    resolution so that it can be sent again at a new scale after zooming,
    and in full when the program finishes."""

    def __init__(self, figure, pid):
        self.figure = figure
        self.pid = pid
        # guards the following, which the transport's reader thread changes
        # (set_scale) as well as the program
        self._lock = threading.Lock()
        # the scale (data units per device pixel), the latest image (colour
        # table indices, full resolution) and the sampling it was sent with
        self._scale = (None, None)
        self._image = None
        self._steps = None

    def _frame(self, image, vmin, vmax, clear, prims):
        # one message for images and overlays, so that the server can merge
        # them (see protocol.merge)
        self.figure._send("frame", self.pid, image, vmin, vmax, clear, prims)

    def show_ccd(self, ccd, vmin, vmax):
        # send colour table indices rather than intensities: all that is
        # displayed, in a quarter of the bytes (see scaling.ccd_levels). They
        # are new arrays, so may be sent after this returns. The limits 0 and
        # 255 map them straight onto the table.
        image = ccd_levels(ccd, vmin, vmax)
        with self._lock:
            self._image = image
            sampled, self._steps = sample_image(image, *self._scale)
            self._frame(sampled, 0.0, 255.0, True, [])

    def set_scale(self, ux, uy):
        """Sets the scale the panel is shown at (None, None for full
        resolution), sending the latest image again if it needs sampling
        differently. Overlays and intensity limits are kept."""
        with self._lock:
            self._scale = (ux, uy)
            if self._image is None:
                return
            sampled, steps = sample_image(self._image, ux, uy)
            if steps != self._steps:
                self._steps = steps
                self.figure._send("resample", self.pid, sampled)

    def draw(self, primitives):
        prims = list(primitives)
        if prims:
            self._frame(None, None, None, False, prims)

    def clear_overlays(self):
        self._frame(None, None, None, True, [])

    def cursor(self, x, y):
        reply = self.figure._call("cursor", self.pid, x, y, False)
        if reply is None:
            return (x, y, "q")
        return tuple(reply[1:4])


class QtXYPanel(XYPanel):
    def __init__(self, figure, pid):
        self.figure = figure
        self.pid = pid

    def series(self, dcol, ecol=None, ms=None):
        sid = next(self.figure._sids)
        self.figure._send("series", self.pid, sid, dcol, ecol, ms)
        return QtSeries(self.figure, sid)

    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        self.figure._send("limits", self.pid, x1, x2, y1, y2)

    def pan(self, dx):
        self.figure._send("xpan", self.pid, float(dx))

    def draw(self, primitives):
        prims = list(primitives)
        if prims:
            self.figure._send("xy_draw", self.pid, False, prims)

    def clear_overlays(self):
        self.figure._send("xy_draw", self.pid, True, [])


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
    def __init__(self, figure, sid):
        self.figure = figure
        self.sid = sid

    def append(self, t, f, fe, symb):
        self.figure._send("append", self.sid, *_arrays(t, f, fe, symb))

    def set_data(self, t, f, fe, symb):
        self.figure._send("set_data", self.sid, *_arrays(t, f, fe, symb))

    def trim(self, tmin):
        self.figure._send("trim", self.sid, float(tmin))


#
# In-process transport
#


class InProcessTransport:
    """Draws in this process, handing messages straight to a Dispatcher.
    'hidden' is for hardcopy: windows are never shown on screen."""

    def __init__(self, hidden):
        from .app import get_app
        from .dispatch import Dispatcher

        self.hidden = hidden
        self._last_refresh = 0.0
        # hardcopy needs no display, unless windows will be shown too
        self.app = get_app(offscreen=hidden and not INPROCESS)
        self.dispatcher = Dispatcher(hidden=hidden)
        self._listeners = {}

    def send(self, msg):
        self.dispatcher.handle(msg, self._notice)

    def _notice(self, msg):
        """Passes on the dispatcher's unprompted messages: only 'closed', as
        images need no sampling to be drawn in-process (so 'view' is
        ignored)."""
        if msg[0] == "closed":
            callback = self._listeners.get(msg[1])
            if callback is not None:
                callback(msg[0], *msg[2:])

    def add_listener(self, token, callback):
        """Calls ``callback(op, *args)`` for the unprompted messages the
        dispatcher sends to figure 'token'."""
        self._listeners[token] = callback

    def remove_listener(self, token):
        self._listeners.pop(token, None)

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
        return ("sync",)

    def hold(self):
        if self.hidden:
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

    def __init__(self, timeout=20.0):
        from multiprocessing.connection import Client

        address, family, keyfile, logfile = server_files()
        self.logfile = logfile
        self.alive = False
        self._warned = False
        self.outbox = Outbox()
        self._call_lock = threading.Lock()
        # replies to calls, and the callbacks for unprompted messages by
        # figure token, both fed by the reader thread
        self._replies = queue.Queue()
        self._listeners = {}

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
        self._reader = threading.Thread(target=self._read_loop, daemon=True)
        self._reader.start()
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

    def _read_loop(self):
        """Reads messages from the server (in the background thread): replies
        go to the waiting call, unprompted messages (image panel scales, a
        window closed) to their figure."""
        while True:
            try:
                msg = recv_msg(self.conn)
            except (OSError, EOFError) as err:
                if self.alive:
                    self._dead(err)
                # wake up any call waiting for a reply
                self._replies.put(None)
                return
            if msg[0] in NOTICES:
                callback = self._listeners.get(msg[1])
                if callback is not None:
                    try:
                        callback(msg[0], *msg[2:])
                    except Exception as err:  # never kill the reader
                        warnings.warn(f"error handling a plot server notice: {err!r}")
            else:
                self._replies.put(msg)

    def add_listener(self, token, callback):
        """Calls ``callback(op, *args)``, from the reader thread, for the
        unprompted messages the server sends to figure 'token'."""
        self._listeners[token] = callback

    def remove_listener(self, token):
        self._listeners.pop(token, None)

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
            return self._replies.get()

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


def server_status(timeout=10.0):
    """Describes the plot server for this user and display. Returns None if
    none is running, else a dict with 'protocol' (the server's protocol
    version, None if it did not answer) and 'compatible' (whether it speaks
    this hipercam's protocol), and for a compatible server the contents of
    its 'status' reply (see protocol.py)."""
    from multiprocessing import AuthenticationError
    from multiprocessing.connection import Client

    address, family, keyfile, logfile = server_files()
    if not os.path.exists(keyfile):
        return None
    try:
        conn = Client(address, family=family, authkey=read_or_make_key(keyfile))
    except (OSError, EOFError, AuthenticationError):
        return None

    def receive():
        if not conn.poll(timeout):
            raise TimeoutError
        return recv_msg(conn)

    try:
        send_msg(conn, ("hello", PROTOCOL_VERSION))
        status, protocol = receive()
        info = {"protocol": protocol, "compatible": status == "ok"}
        if info["compatible"]:
            send_msg(conn, ("status",))
            info.update(receive()[1])
        return info
    except (OSError, EOFError, TimeoutError):
        return {"protocol": None, "compatible": False}
    finally:
        conn.close()


_socket = None


def socket_transport():
    """The connection to the plot server, shared by all figures (re-made if
    the server has gone)."""
    global _socket
    if _socket is None or not _socket.alive:
        _socket = SocketTransport()
    return _socket


def open_qt_figure(title, geometry, plotfile=None, default_size=None):
    """Factory for the 'pyqtgraph' backend (see hipercam.plotting). Windows
    are identified by their title, files by their path."""
    if plotfile is not None:
        if os.path.splitext(plotfile)[1][1:].lower() not in FILE_TYPES:
            raise ValueError(
                f"the pyqtgraph plotting backend cannot write '{plotfile}': its"
                f" file types are {', '.join(FILE_TYPES)}"
            )
        path = os.path.abspath(plotfile)
        return QtFigure(
            inprocess_transport(True), path, title, geometry, path, default_size
        )
    transport = inprocess_transport(False) if INPROCESS else socket_transport()
    return QtFigure(transport, title, title, geometry, default_size=default_size)
