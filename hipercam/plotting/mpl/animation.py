# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
:class:`AnimationManager`, for animated (blitted) matplotlib plots.
"""

from abc import ABC, abstractmethod

import matplotlib.pyplot as plt


class AnimationManager(ABC):
    """Abstract class to manage an animated matplotlib plot.

    Basic design comes from the example in the matplotlib documentation:
    https://matplotlib.org/stable/users/explain/animations/blitting.html
    """

    def __init__(self, fig):
        """Initialises the animated plot using the given figure."""
        self.fig = fig  # ensure we have a reference to the figure

        # default holding dict for animated artists
        self.artists = {}

        # register a callback to save the background when the figure is drawn
        self._bg = None
        self.fig.canvas.mpl_connect("draw_event", self.on_draw)

    @abstractmethod
    def draw_artists(self):
        """Draw all of the animated axes and artists.

        Must be implemented by subclasses to draw the specific artists
        using `self.fig.draw_artist()`.

        Note that includes the axes themselves, which are not automatically updated
        when created with `animated=True`.
        So you need to call `self.fig.draw_artist(ax)` for each axes you want to draw,
        in addition to any other artists.
        """
        pass

    def on_draw(self, event):
        """Callback to register with 'draw_event'."""
        if event is not None and event.canvas != self.fig.canvas:
            raise RuntimeError
        # save the background
        self._bg = self.fig.canvas.copy_from_bbox(self.fig.bbox)
        # redraw the animated artists on top of the background
        self.draw_artists()

    def refresh(self, redraw=False):
        """Redraws the animated artists.

        Safe to call repeatedly to keep the window responsive even if the data has
        not changed (with `redraw=False`).
        If the data has changed (i.e. in `update()`), then call with `redraw=True`.
        """
        if self._bg is None:
            # no background saved yet, so just draw everything
            self.on_draw(None)
        elif redraw:
            # restore the background
            self.fig.canvas.restore_region(self._bg)
            # draw the animated artists on top of the background
            self.draw_artists()
            # redraw the canvas with the updated artists
            self.fig.canvas.blit(self.fig.bbox)

        # flush events to keep the window responsive
        self.fig.canvas.flush_events()

    @abstractmethod
    def update(self, *args, **kwargs):
        """Create or update the animated artists.

        Must be implemented by subclasses to update the data of the artists.

        Normal usage is to create the artists if they do not exist yet,
        and store references to them in the instance (e.g. in a dict or list called
        `self.artists`), and then on subsequent calls update the data of the artists
        using `set_data()` or similar methods.

        After updating the data, you should call `self.refresh(redraw=True)`
        to redraw the image artists.
        """
        pass

    def show(self):
        """Show the figure."""
        plt.show(block=False)
        plt.pause(0.1)

    @property
    def is_open(self):
        """Check if the figure is still open."""
        return plt.fignum_exists(self.fig.number)
