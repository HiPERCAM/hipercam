"""
Messages exchanged between hipercam programs and the pyqtgraph plot
server, and the queue used to hold them.

Messages are tuples whose first element names the operation. Everything in
them is plain data (numbers, strings, numpy arrays, CcdImage and
primitives) so they can be pickled. Figures are identified by a 'token'
unique to each opened figure; panels and series by integers. Colours are
names or (r,g,b) tuples (see :mod:`hipercam.plotting.style`).

Client -> server (no reply unless noted)::

  ("hello", version)                                  -> ("ok", version) or
                                                         ("mismatch", version)
  ("open", token, name, title, geometry, hidden, default_size)
      (name identifies the window: its title on screen, the file's path
      for hardcopy; geometry is (width, height, xpos, ypos), see
      hipercam.plotting.memory, and applies to new windows only)
  ("image_panels", token, titles, nx, ny, limits, lut)
  ("xy_panels", token, specs, xlabel)
  ("frame", token, pid, image, vmin, vmax, clear, prims)   [coalesced]
  ("resample", token, pid, image)                          [coalesced]
  ("xy_draw", token, pid, clear, prims)                    [coalesced]
  ("limits", token, pid, x1, x2, y1, y2)                   [coalesced]
  ("xpan", token, pid, dx)
  ("series", token, pid, sid, dcol, ecol, ms)
  ("append", token, sid, t, f, fe, symb)
  ("set_data", token, sid, t, f, fe, symb)
  ("trim", token, sid, tmin)
  ("cursor", token, pid, x, y, anywhere)              -> ("cursor", x, y, key, pid)
  ("events", token)                                   -> ("events", [(pid, x, y, key)])
  ("geometry", token)                                 -> ("geometry", geometry | None)
  ("save", token, path)                               -> ("saved", path)
  ("sync",)                                           -> ("sync",)
  ("stats",)                                          -> ("stats", dict)
  ("status",)                                         -> ("status", dict)
  ("close", token)
  ("shutdown",)

Server -> client, unprompted (not a reply)::

  ("view", token, pid, ux, uy)
  ("closed", token, geometry)

'view' gives the scale of an image panel, in data units per device pixel
in x and y, when it is first shown and whenever zooming or resizing
changes it. The client uses it to send images sampled at about the
resolution of the screen (every n-th pixel, as the server would draw them
anyway), so that large images cost less to send. 'closed' tells a figure that
the user has closed its window, so that the program can stop, and the
window's geometry then, for window memory. 'geometry' asks for the
geometry of a figure's window while it is open (None for hardcopy, or a
window the figure no longer owns).

'status' describes the server, for hplotserver: its hipercam version, its
process id, its open windows (title, and whether a program is drawing in
it) and the 'stats' counters. 'resample' replaces the
image shown in a panel by the same image sampled differently (after the
scale has changed, or at full resolution when the program finishes),
leaving overlays and intensity limits as they are.

'Coalesced' messages for the same panel can be merged while they wait to be
sent or drawn: a new image replaces an older one that has not been shown
yet, so a slow display skips frames rather than falling behind. Everything
else is delivered in order.
"""

import collections
import itertools
import pickle
import threading
import time

#: bump whenever the messages change incompatibly
PROTOCOL_VERSION = 12

COALESCED = ("frame", "resample", "xy_draw", "limits")

#: messages the server sends unprompted, each to the figure whose token
#: follows the message's name
NOTICES = ("view", "closed")


#: socket buffer size. The small default buffers of Unix sockets (8 kB on
#: macOS) make sending a full-frame image ~6 times slower.
SOCKET_BUFFER = 4 * 1024 * 1024


def send_msg(conn, msg):
    """Sends a message over a multiprocessing Connection. (Connection.send
    would pickle with the default protocol, which copies numpy arrays
    less efficiently than the highest one.)"""
    conn.send_bytes(pickle.dumps(msg, protocol=pickle.HIGHEST_PROTOCOL))


def recv_msg(conn):
    """Waits for and returns a message sent by send_msg."""
    return pickle.loads(conn.recv_bytes())


def tune_connection(conn):
    """Enlarges the socket buffers of a multiprocessing Connection (no-op
    where not applicable, e.g. Windows pipes)."""
    import socket

    try:
        sock = socket.socket(fileno=conn.fileno())
    except (OSError, ValueError, AttributeError):
        return
    try:
        for opt in (socket.SO_SNDBUF, socket.SO_RCVBUF):
            try:
                sock.setsockopt(socket.SOL_SOCKET, opt, SOCKET_BUFFER)
            except OSError:
                pass
    finally:
        sock.detach()


def coalesce_key(msg):
    """Key under which a message may be merged with an earlier one, or None."""
    # (op, token, pid): one queued message of each kind per panel
    return msg[:3] if msg[0] in COALESCED else None


def merge(old, new):
    """Merges two coalescable messages with the same key."""
    op = new[0]
    if op == "frame":
        image, clear, prims = new[3], new[6], new[7]
        # a new image or a clear replaces the older message outright;
        # otherwise its overlays are added to the older ones
        if image is not None or clear:
            return new
        return old[:7] + (list(old[7]) + list(prims),)
    if op == "resample":
        # only the latest sampling matters
        return new
    if op == "xy_draw":
        clear, prims = new[3], new[4]
        if clear:
            return new
        return old[:4] + (list(old[4]) + list(prims),)
    if op == "limits":
        # None means "unchanged", so only the limits given replace the old
        return new[:3] + tuple(o if n is None else n for o, n in zip(old[3:], new[3:]))
    raise ValueError(f"cannot merge {op}")


class Outbox:
    """Thread-safe FIFO queue of messages in which coalescable messages are
    merged with any waiting message of the same key (keeping the position of
    the earlier one). Items may carry extra data (e.g. the connection they
    came from) via 'tag'; merging is only done between items with the same
    tag."""

    def __init__(self):
        self._cond = threading.Condition()
        # keys in delivery order; the messages themselves are in _items so
        # that a coalescable one can be found by key and merged in place
        self._order = collections.deque()
        self._items = {}
        # unique keys for messages that are never merged
        self._count = itertools.count()
        # messages taken by get() but not yet done(), so that wait_empty()
        # also waits for the one being sent
        self._busy = 0

    def put(self, msg, tag=None):
        key = coalesce_key(msg)
        with self._cond:
            if key is not None:
                key = (tag, key)
                if key in self._items:
                    t, old = self._items[key]
                    self._items[key] = (t, merge(old, msg))
                    return
            else:
                key = next(self._count)
            self._items[key] = (tag, msg)
            self._order.append(key)
            self._cond.notify_all()

    def get(self, timeout=None):
        """Waits for and returns (tag, msg), or None on timeout. The caller
        must call done() once it has dealt with the message."""
        with self._cond:
            if not self._cond.wait_for(lambda: self._order, timeout):
                return None
            key = self._order.popleft()
            self._busy += 1
            return self._items.pop(key)

    def get_all(self):
        """Returns all waiting (tag, msg) without waiting."""
        with self._cond:
            items = [self._items.pop(key) for key in self._order]
            self._order.clear()
            return items

    def done(self):
        with self._cond:
            self._busy -= 1
            self._cond.notify_all()

    def wait_empty(self, timeout=None):
        """Waits until all messages have been taken and dealt with. Returns
        False on timeout."""
        deadline = None if timeout is None else time.monotonic() + timeout
        with self._cond:
            while self._order or self._busy:
                remaining = None if deadline is None else deadline - time.monotonic()
                if remaining is not None and remaining <= 0:
                    return False
                self._cond.wait(remaining)
            return True
