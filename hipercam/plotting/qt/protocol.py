"""
Messages exchanged between hipercam programs and the pyqtgraph plot
server, and the queue used to hold them.

Messages are tuples whose first element names the operation. Everything in
them is plain data (numbers, strings, numpy arrays, CcdImage and
primitives) so they can be pickled. Devices are identified by a 'token'
unique to each opened device; panels and series by integers.

Client -> server (no reply unless noted)::

  ("hello", version)                                  -> ("ok", version) or
                                                         ("mismatch", version)
  ("open", token, name, title, width, height, hidden, default_size)
  ("image_panels", token, titles, nx, ny, limits, lut)
  ("xy_panels", token, specs, xlabel)
  ("frame", token, pid, image, vmin, vmax, clear, prims)   [coalesced]
  ("xy_draw", token, pid, clear, prims)                    [coalesced]
  ("limits", token, pid, x1, x2, y1, y2)                   [coalesced]
  ("xpan", token, pid, dx)
  ("series", token, pid, sid, dcol, ecol, ch)
  ("append", token, sid, t, f, fe, symb)
  ("set_data", token, sid, t, f, fe, symb)
  ("trim", token, sid, tmin)
  ("cursor", token, pid, x, y, anywhere)              -> ("cursor", x, y, key, pid)
  ("events", token)                                   -> ("events", [(pid, x, y, key)])
  ("save", token, path)                               -> ("saved", path)
  ("sync",)                                           -> ("sync",)
  ("stats",)                                          -> ("stats", dict)
  ("close", token)
  ("shutdown",)

'Coalesced' messages for the same panel can be merged while they wait to be
sent or drawn: a new image replaces an older one that has not been shown
yet, so a slow display skips frames rather than falling behind. Everything
else is delivered in order.
"""

import collections
import itertools
import threading
import time

#: bump whenever the messages change incompatibly
PROTOCOL_VERSION = 3

COALESCED = ("frame", "xy_draw", "limits")


#: socket buffer size. The small default buffers of Unix sockets (8 kB on
#: macOS) make sending a full-frame image ~6 times slower.
SOCKET_BUFFER = 4 * 1024 * 1024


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
    op = msg[0]
    if op in COALESCED:
        return (op, msg[1], msg[2])
    return None


def merge(old, new):
    """Merges two coalescable messages with the same key."""
    op = new[0]
    if op == "frame":
        _, token, pid, image, vmin, vmax, clear, prims = new
        if image is not None or clear:
            return new
        return old[:7] + (list(old[7]) + list(prims),)
    elif op == "xy_draw":
        _, token, pid, clear, prims = new
        if clear:
            return new
        return old[:4] + (list(old[4]) + list(prims),)
    elif op == "limits":
        values = tuple(o if n is None else n for o, n in zip(old[3:], new[3:]))
        return new[:3] + values
    raise ValueError(f"cannot merge {op}")


class Outbox:
    """Thread-safe FIFO queue of messages in which coalescable messages are
    merged with any waiting message of the same key (keeping the position of
    the earlier one). Items may carry extra data (e.g. the connection they
    came from) via 'tag'; merging is only done between items with the same
    tag."""

    def __init__(self):
        self._cond = threading.Condition()
        self._order = collections.deque()
        self._items = {}
        self._count = itertools.count()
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
            if not self._order and not self._cond.wait_for(
                lambda: self._order, timeout
            ):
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

    def __len__(self):
        with self._cond:
            return len(self._order)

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
