"""
Applies protocol messages (see protocol.py) to plot windows. Shared by the
plot server and the in-process host.

Windows are identified by name (the '1' of '1/xs') and survive the devices
that use them: opening a device on an existing window clears it and makes
the new device its owner; messages from any previous owner are ignored.
"""

from .app import use_opengl
from .scene import DEFAULT_SIZE, PlotWindow, SeriesView

#: resolution used to convert inches to pixels for hardcopy
HARDCOPY_DPI = 85


class Dispatcher:
    def __init__(self, hidden=False):
        self.hidden = hidden
        self.use_gl = use_opengl() and not hidden
        self.windows = {}
        self.owners = {}
        # counters for diagnostics / benchmarks
        self.stats = {"messages": 0, "images": 0}

    def handle(self, msg, reply):
        """Applies one message. 'reply' is called with the reply for messages
        that expect one (possibly later, for 'cursor')."""
        self.stats["messages"] += 1
        method = getattr(self, "_" + msg[0], None)
        if method is None:
            raise ValueError(f"unknown plot message '{msg[0]}'")
        method(reply, *msg[1:])

    def flush(self):
        """Brings plots up to date after a batch of messages."""
        for win in self.windows.values():
            if not win.closed:
                win.flush()

    def visible_windows(self):
        """Windows a user can see (none on headless Qt platforms)."""
        from pyqtgraph.Qt import QtWidgets

        if QtWidgets.QApplication.platformName() in ("offscreen", "minimal"):
            return []
        return [
            w for w in self.windows.values() if not (w.closed or w.hidden) and w.isVisible()
        ]

    def _window(self, token):
        win = self.owners.get(token)
        if win is None or win.owner != token or win.closed:
            return None
        return win

    def _dpi(self):
        if self.hidden:
            return HARDCOPY_DPI
        from pyqtgraph.Qt import QtWidgets

        screen = QtWidgets.QApplication.primaryScreen()
        return screen.logicalDotsPerInch() if screen is not None else 96

    # message handlers
    def _open(self, reply, token, name, title, width, height, hidden, default_size):
        name = name or "1"
        win = self.windows.get(name)
        new = win is None or win.closed
        if new:
            win = PlotWindow(name, title, self.use_gl and not hidden, hidden or self.hidden)
            self.windows[name] = win
        else:
            win.reset()
            win.set_title(title)
        win.owner = token
        self.owners[token] = win
        if not (width > 0 and height > 0) and new and default_size is not None:
            width, height = default_size
        if width > 0 and height > 0:
            dpi = self._dpi()
            win.resize(int(round(width * dpi)), int(round(height * dpi)))
        elif new:
            win.resize(*((850, 680) if win.hidden else DEFAULT_SIZE))
        win.show()
        if self.visible_windows():
            win.raise_()

    def _image_panels(self, reply, token, titles, nx, ny, limits, lut):
        win = self._window(token)
        if win is not None:
            win.setup_image_panels(titles, nx, ny, limits, lut)

    def _xy_panels(self, reply, token, specs, xlabel):
        win = self._window(token)
        if win is not None:
            win.setup_xy_panels(specs, xlabel)

    def _frame(self, reply, token, pid, image, vmin, vmax, clear, prims):
        win = self._window(token)
        if win is not None:
            win.image_panels[pid].update(image, vmin, vmax, clear, prims)
            if image is not None:
                self.stats["images"] += 1

    def _xy_draw(self, reply, token, pid, clear, prims):
        win = self._window(token)
        if win is not None:
            win.xy_panels[pid].draw(clear, prims)

    def _limits(self, reply, token, pid, x1, x2, y1, y2):
        win = self._window(token)
        if win is not None:
            win.xy_panels[pid].set_limits(x1, x2, y1, y2)

    def _xpan(self, reply, token, pid, dx):
        win = self._window(token)
        if win is not None:
            win.xy_panels[pid].pan(dx)

    def _series(self, reply, token, pid, sid, dcol, ecol, ch):
        win = self._window(token)
        if win is not None:
            panel = win.xy_panels[pid]
            series = SeriesView(panel, dcol, ecol, ch)
            panel.series.append(series)
            win.series[sid] = series

    def _append(self, reply, token, sid, t, f, fe, symb):
        win = self._window(token)
        if win is not None:
            win.series[sid].append(t, f, fe, symb)

    def _set_data(self, reply, token, sid, t, f, fe, symb):
        win = self._window(token)
        if win is not None:
            win.series[sid].set_data(t, f, fe, symb)

    def _trim(self, reply, token, sid, tmin):
        win = self._window(token)
        if win is not None:
            win.series[sid].trim(tmin)

    def _cursor(self, reply, token, pid, x, y, anywhere):
        win = self._window(token)
        if win is None or win.hidden:
            reply(("cursor", x, y, "q", pid))
        else:
            win.flush()
            win.start_cursor(pid, x, y, anywhere, reply)

    def _events(self, reply, token):
        win = self._window(token)
        reply(("events", [] if win is None else win.take_events()))

    def _save(self, reply, token, path):
        win = self._window(token)
        if win is not None:
            win.flush()
            win.export(path)
        reply(("saved", path))

    def _sync(self, reply):
        self.flush()
        reply(("sync",))

    def _stats(self, reply):
        self.flush()
        reply(("stats", dict(self.stats)))

    def _close(self, reply, token):
        win = self.owners.pop(token, None)
        if win is not None and win.owner == token:
            win.owner = None
            if win.hidden:
                win.close()
                win.deleteLater()
                self.windows.pop(win.name, None)
