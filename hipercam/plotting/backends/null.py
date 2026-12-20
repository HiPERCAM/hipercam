"""
A backend that draws nothing ('null'). Never imports a graphics
library, so it is safe on headless machines and in tests.
"""

from ..base import Figure, ImagePanel, XYPanel, Series


class NullSeries(Series):
    def append(self, t, f, fe, symb):
        pass

    def set_data(self, t, f, fe, symb):
        pass

    def trim(self, tmin):
        pass


class NullXYPanel(XYPanel):
    def series(self, dcol, ecol=None, ch=None):
        return NullSeries()

    def set_limits(self, x1=None, x2=None, y1=None, y2=None):
        pass

    def pan(self, dx):
        pass

    def draw(self, primitives):
        pass

    def clear_overlays(self):
        pass


class NullImagePanel(ImagePanel):
    def show_ccd(self, ccd, vmin, vmax):
        pass

    def draw(self, primitives):
        pass

    def clear_overlays(self):
        pass

    def cursor(self, x, y):
        return (x, y, "q")


class NullFigure(Figure):
    def image_panels(self, titles, nx, xlo, xhi, ylo, yhi, cmap=None):
        return [NullImagePanel() for _ in titles]

    def cursor(self, x, y, panel=0):
        return (panel, x, y, "q")

    def xy_panels(self, specs, xlabel=""):
        return [NullXYPanel() for _ in specs]

    def refresh(self):
        pass

    def idle(self, seconds):
        import time

        if seconds > 0:
            time.sleep(seconds)

    def close(self):
        pass


def open_null_figure(title, width, height, plotfile=None, default_size=None):
    """Factory for the 'null' backend (see hipercam.plotting): no window,
    and no file is written."""
    return NullFigure()
