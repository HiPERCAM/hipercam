"""
Applies protocol messages (see protocol.py) to plot windows. Shared by the
plot server and the in-process host.

Windows are identified by name (the title of an on-screen window, the path
of a hardcopy file) and survive the figures that use them: opening a figure
on an existing window clears it and makes the new figure its owner; messages
from any previous owner are ignored.
"""

import functools
import os

from .app import offscreen_platform, use_opengl
from .scene import DEFAULT_SIZE, PlotWindow, SeriesView, screen_dpi

#: resolution used to convert inches to pixels for hardcopy
HARDCOPY_DPI = 85

#: default size in pixels of a new hardcopy window
HARDCOPY_SIZE = (850, 680)


def _owned(handler):
    """Decorates a message handler that just draws in the window of the
    message's token: it is called as handler(self, win, *args) in place of
    handler(self, reply, token, *args), and not at all if the figure no
    longer owns a window (a later figure took it over, or it was closed)."""

    @functools.wraps(handler)
    def wrapper(self, reply, token, *args):
        win = self._window(token)
        if win is not None:
            handler(self, win, *args)

    return wrapper


class Dispatcher:
    def __init__(self, hidden=False):
        self.hidden = hidden
        self.use_gl = use_opengl() and not hidden
        # windows by name, and the window each figure's token owns (or last
        # owned)
        self.windows = {}
        self.owners = {}
        # counters for diagnostics / benchmarks
        self.stats = {"messages": 0, "images": 0, "resamples": 0}

    def handle(self, msg, reply):
        """Applies one message by calling the handler _<op>(reply, *args).
        'reply' is called with the reply for messages that expect one
        (possibly later, for 'cursor')."""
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
        if offscreen_platform():
            return []
        return [
            w
            for w in self.windows.values()
            if not (w.closed or w.hidden) and w.isVisible()
        ]

    def _window(self, token):
        """The open window owned by a figure, or None."""
        win = self.owners.get(token)
        if win is None or win.owner != token or win.closed:
            return None
        return win

    # message handlers (see protocol.py for the messages)
    def _open(self, reply, token, name, title, geometry, hidden, default_size):
        win = self.windows.get(name)
        new = win is None or win.closed
        if new:
            win = PlotWindow(name, title, self.use_gl and not hidden, hidden or self.hidden)
            self.windows[name] = win
        else:
            # re-use the window, keeping its size and position
            win.reset()
            win.set_title(title)
        win.owner = token
        # messages to the figure that are not replies, e.g. the scale of an
        # image panel
        win.notify = reply
        self.owners[token] = win

        # a window that is already open keeps its size and position, which
        # the user may have changed since they were stored (window memory).
        # A new one gets the size asked for (inches), else the program's
        # default, else DEFAULT_SIZE, and the position asked for, if any.
        if new:
            width, height, xpos, ypos = geometry
            if not (width > 0 and height > 0) and default_size is not None:
                width, height = default_size
            if win.hidden:
                if width > 0 and height > 0:
                    win.resize(int(round(width * HARDCOPY_DPI)),
                               int(round(height * HARDCOPY_DPI)))
                else:
                    win.resize(*HARDCOPY_SIZE)
            elif width > 0 and height > 0:
                win.set_window_geometry(width, height, xpos, ypos)
            else:
                dpi = screen_dpi()
                win.set_window_geometry(
                    DEFAULT_SIZE[0] / dpi, DEFAULT_SIZE[1] / dpi, xpos, ypos
                )
        win.show()
        if self.visible_windows():
            win.raise_()

    @_owned
    def _image_panels(self, win, titles, nx, ny, limits, lut):
        win.setup_image_panels(titles, nx, ny, limits, lut)

    @_owned
    def _xy_panels(self, win, specs, xlabel):
        win.setup_xy_panels(specs, xlabel)

    @_owned
    def _frame(self, win, pid, image, vmin, vmax, clear, prims):
        win.image_panels[pid].update(image, vmin, vmax, clear, prims)
        if image is not None:
            self.stats["images"] += 1

    @_owned
    def _resample(self, win, pid, image):
        win.image_panels[pid].resample(image)
        self.stats["resamples"] += 1

    @_owned
    def _xy_draw(self, win, pid, clear, prims):
        win.xy_panels[pid].draw(clear, prims)

    @_owned
    def _limits(self, win, pid, x1, x2, y1, y2):
        win.xy_panels[pid].set_limits(x1, x2, y1, y2)

    @_owned
    def _xpan(self, win, pid, dx):
        win.xy_panels[pid].pan(dx)

    @_owned
    def _series(self, win, pid, sid, dcol, ecol, ms):
        panel = win.xy_panels[pid]
        series = SeriesView(panel, dcol, ecol, ms)
        panel.series.append(series)
        win.series[sid] = series

    @_owned
    def _append(self, win, sid, t, f, fe, symb):
        win.series[sid].append(t, f, fe, symb)

    @_owned
    def _set_data(self, win, sid, t, f, fe, symb):
        win.series[sid].set_data(t, f, fe, symb)

    @_owned
    def _trim(self, win, sid, tmin):
        win.series[sid].trim(tmin)

    # handlers that reply (whether or not the figure still owns a window, as
    # the client waits for the reply)
    def _cursor(self, reply, token, pid, x, y, anywhere):
        win = self._window(token)
        if win is None or win.hidden:
            # no one to press a key: as if 'q' had been pressed at once
            reply(("cursor", x, y, "q", pid))
        else:
            win.flush()
            win.start_cursor(pid, x, y, anywhere, reply)

    def _geometry(self, reply, token):
        win = self._window(token)
        reply(("geometry", None if win is None or win.hidden else win.window_geometry()))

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

    def _status(self, reply):
        import hipercam

        windows = [
            {"title": win.windowTitle(), "in_use": win.owner is not None}
            for win in self.windows.values()
            if not (win.closed or win.hidden)
        ]
        reply(("status", {
            "version": hipercam.__version__, "pid": os.getpid(),
            "windows": windows, "stats": dict(self.stats),
        }))

    def _close(self, reply, token):
        win = self.owners.pop(token, None)
        if win is not None and win.owner == token:
            # on-screen windows stay up for the user (and the next figure);
            # hidden (hardcopy) ones are no further use
            win.owner = None
            win.notify = None
            if win.hidden:
                win.close()
                win.deleteLater()
                self.windows.pop(win.name, None)
