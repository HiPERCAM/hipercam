"""
Fast plot items for pyqtgraph views: an image item and a "dots" item for
light curve points, plus decimation of light curves (stride sampling for
points, min/max for lines).

FastImageItem
-------------

pyqtgraph's ImageItem converts float data to an ARGB image with
single-threaded numpy every time it renders (and, with autoDownsample,
block-averages the full image first). For hipercam's purposes all that is
needed is "linear levels -> colour table", so this item does exactly that
in one pass, in multi-threaded C++ (the _display_cpp extension; numpy if it
is not built):

* the image is sampled at (at most) the resolution of the screen: when a
  window holds more data pixels than device pixels, every n-th pixel is
  taken, as PGPLOT's pggray does (rather than averaging), so noise looks the
  same as it did, and only the sampled pixels are read;
* levels and the colour table (by default greyscale, white = low, black =
  high) are applied in the same pass, writing straight into a buffer that a
  QImage wraps without copying. Programs normally send images already
  converted to colour table indices (uint8, see scaling.ccd_levels), which
  are a quarter of the size of float32 to send; then only the table is
  applied.

The image is re-sampled when the view zooms or resizes.

DotsItem
--------

pyqtgraph's ScatterPlotItem keeps Python-level records for every point,
which makes updating a light curve of tens of thousands of points cost
tens of milliseconds. Instead, the points (stride sampled to a few per
device pixel column by the caller) are held in a QPolygonF filled directly from
numpy, and each is drawn by stamping one pre-rendered dot.
"""

import math

import numpy as np
import pyqtgraph as pg
import pyqtgraph.functions as fn
from pyqtgraph.Qt import QtCore, QtGui

from ..cmaps import GREY, to_argb32
from ..scaling import level_scale

try:
    # C++ (hipercam/plotting/display.cpp): multi-threaded, runs without the GIL
    from .._display_cpp import levels_to_argb as _levels_to_argb
    from .._display_cpp import to_argb as _to_argb

    HAVE_CPP = True

except ImportError:  # pragma: no cover - extension not built

    def _to_argb(img, sy, sx, lo, scale, lut, out):
        sub = img[::sy, ::sx]
        v = np.nan_to_num((sub - lo) * scale, nan=255.0)
        out[...] = lut[np.clip(v, 0.0, 255.0).astype(np.uint32)]

    def _levels_to_argb(img, sy, sx, lut, out):
        out[...] = lut[img[::sy, ::sx]]

    HAVE_CPP = False


FORMAT = QtGui.QImage.Format.Format_ARGB32_Premultiplied


#: the standard greyscale as ARGB32
GREY_ARGB = to_argb32(GREY)


class FastImageItem(pg.GraphicsObject):
    """Image filling 'rect' (data coordinates, row 0 at the bottom). Set the
    data with set_image(data, vmin, vmax): vmin is shown in the first colour
    of the look-up table 'lut' (256 ARGB32 values; default greyscale, white),
    vmax in the last (black); vmin > vmax reverses this."""

    def __init__(self, rect, downsample=True, lut=None):
        super().__init__()
        self.rect = QtCore.QRectF(rect)
        self.downsample = downsample
        self.lut = GREY_ARGB if lut is None else np.ascontiguousarray(lut, dtype=np.uint32)
        self.data = None
        self.lo = 0.0
        self.scale = 1.0
        self.buf = None
        self.qimage = None
        self.strides = None

    def set_image(self, data, vmin, vmax):
        """Sets the image: float intensities, shown with the limits vmin and
        vmax, or uint8 colour table indices (from scaling.ccd_levels), shown
        as they are (vmin and vmax are ignored)."""
        self.data = data
        self.lo, self.scale = level_scale(vmin, vmax)
        self._render()
        self.update()

    def _sample_strides(self):
        """Data pixels per device pixel, rounded down (>= 1), in x and y."""
        vb = self.getViewBox()
        if not self.downsample or vb is None:
            return 1, 1
        # data units per screen pixel (the item has no transform of its own)
        ux, uy = vb.viewPixelSize()
        view = self.getViewWidget()
        dpr = view.devicePixelRatioF() if view is not None else 1.0
        ny, nx = self.data.shape

        def stride(units, size):
            # data pixels per device pixel = data units per device pixel /
            # data units per data pixel ('size')
            return max(1, int(units / (dpr * size))) if size > 0 else 1

        return stride(ux, self.rect.width() / nx), stride(uy, self.rect.height() / ny)

    def _render(self):
        if self.data is None:
            return
        self.strides = sx, sy = self._sample_strides()
        ny, nx = self.data.shape
        # size of data[::sy, ::sx]; the buffer is re-used while that is fixed
        shape = ((ny + sy - 1) // sy, (nx + sx - 1) // sx)
        if self.buf is None or self.buf.shape != shape:
            self.buf = np.empty(shape, dtype=np.uint32)
        if self.data.dtype == np.uint8:
            # colour table indices already: just look them up
            data = np.ascontiguousarray(self.data)
            _levels_to_argb(data, sy, sx, self.lut, self.buf)
        else:
            # the C++ code needs C-ordered float32 (no copy if it is already)
            data = np.ascontiguousarray(self.data, dtype=np.float32)
            _to_argb(data, sy, sx, self.lo, self.scale, self.lut, self.buf)
        # a new QImage each time: OpenGL paint engines cache textures by
        # QImage, so changing the buffer under an old one could show stale data
        self.qimage = pg.functions.ndarray_to_qimage(self.buf, FORMAT)

    def viewTransformChanged(self):
        # called by pyqtgraph when the view zooms / pans / resizes
        if self.data is not None and self._sample_strides() != self.strides:
            self._render()
            self.update()

    def boundingRect(self):
        return self.rect

    def paint(self, painter, *args):
        if self.qimage is not None:
            painter.drawImage(self.rect, self.qimage)


def stride_slice(n, start, nmax):
    """Slice of n points that takes every step-th, step being the smallest
    power of two leaving at most nmax. 'start' is the absolute index of the
    first point: those chosen are the ones whose absolute index is a
    multiple of step, so the same points stay chosen as the range scrolls or
    grows (no shimmer), and when step doubles half of them remain.

    Used for points rather than min/max decimation because it is an unbiased
    sample: the scatter looks the same at any zoom, whereas the min/max of
    each pixel column shows the envelope of the noise, which widens as the
    view zooms out (and leaves a gap between upper and lower bands). The
    cost is that isolated outliers can be skipped."""
    step = 1
    while n > step * nmax:
        step *= 2
    return slice((-start) % step, n, step)


def minmax_decimate(t, f, nbucket):
    """Reduces points (t, f) to at most ~2*nbucket by keeping the minimum and
    maximum f of each of nbucket runs of consecutive points (the last
    incomplete run is kept whole). Extremes and outliers survive and the
    order of the points is preserved (so the result can be drawn as a
    line). With nbucket = the number of pixel columns, a line through the
    result covers the same pixels as one through all the points; that is
    not so for points (see stride_slice)."""
    n = len(t)
    if n <= 2 * nbucket:
        return t, f
    k = n // nbucket
    m = k * nbucket
    ff = f[:m].reshape(nbucket, k)
    base = np.arange(nbucket) * k
    imin = base + ff.argmin(axis=1)
    imax = base + ff.argmax(axis=1)
    idx = np.empty(2 * nbucket, dtype=np.intp)
    idx[0::2] = np.minimum(imin, imax)
    idx[1::2] = np.maximum(imin, imax)
    idx = np.concatenate((idx, np.arange(m, n)))
    return t[idx], f[idx]


class DotsItem(pg.GraphicsObject):
    """Round dots of a fixed pixel diameter at (x, y) data positions.

    Each dot is stamped from one pre-rendered pixmap with
    QPainter.drawPixmapFragments (as pyqtgraph's ScatterPlotItem does
    internally, without its per-point bookkeeping), which measured more than
    twice as fast as drawing round points with a wide pen. SVG output draws
    vector points instead."""

    def __init__(self, colour, size):
        super().__init__()
        self.colour = QtGui.QColor(colour)
        self.size = float(size)
        self.pen = QtGui.QPen(self.colour)
        self.pen.setCosmetic(True)
        self.pen.setWidthF(max(1.0, self.size))
        self.pen.setCapStyle(QtCore.Qt.PenCapStyle.RoundCap)
        self.poly = None
        self.bounds = QtCore.QRectF()
        self._stamps = {}
        self._frags = pg.Qt.internals.PrimitiveArray(QtGui.QPainter.PixmapFragment, 10)

    def set_points(self, x, y):
        self.prepareGeometryChange()
        if len(x) == 0:
            self.poly = None
            self.bounds = QtCore.QRectF()
        else:
            self.poly = fn.create_qpolygonf(len(x))
            arr = fn.ndarray_from_qpolygonf(self.poly)
            arr[:, 0] = x
            arr[:, 1] = y
            x1, x2, y1, y2 = x.min(), x.max(), y.min(), y.max()
            # pad by the dot size so that whole dots are repainted
            vb = self.getViewBox()
            ux, uy = vb.viewPixelSize() if vb is not None else (0.0, 0.0)
            px, py = self.size * ux, self.size * uy
            self.bounds = QtCore.QRectF(x1 - px, y1 - py, x2 - x1 + 2 * px, y2 - y1 + 2 * py)
        self.update()

    def boundingRect(self):
        return self.bounds

    def _stamp(self, dpr):
        """Pixmap of one dot at device resolution, and its side in pixels."""
        if dpr not in self._stamps:
            side = int(math.ceil(self.size * dpr)) + 2
            img = QtGui.QImage(side, side, QtGui.QImage.Format.Format_ARGB32_Premultiplied)
            img.fill(QtCore.Qt.GlobalColor.transparent)
            p = QtGui.QPainter(img)
            p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
            p.setPen(QtCore.Qt.PenStyle.NoPen)
            p.setBrush(self.colour)
            d = self.size * dpr
            p.drawEllipse(QtCore.QRectF((side - d) / 2, (side - d) / 2, d, d))
            p.end()
            self._stamps[dpr] = (QtGui.QPixmap.fromImage(img), side)
        return self._stamps[dpr]

    def paint(self, painter, *args):
        if self.poly is None:
            return
        engine = painter.paintEngine()
        if engine is not None and engine.type() == QtGui.QPaintEngine.Type.SVG:
            painter.setPen(self.pen)
            painter.drawPoints(self.poly)
            return

        device = painter.device()
        dpr = device.devicePixelRatioF() if device is not None else 1.0
        stamp, side = self._stamp(dpr)
        tr = painter.transform()
        pts = fn.ndarray_from_qpolygonf(tr.map(self.poly))
        np.clip(pts, -(2.0**30), 2.0**30, out=pts)  # avoid Qt overflows
        self._frags.resize(len(pts))
        frags = self._frags.ndarray()
        frags[:, 0:2] = pts
        frags[:, 2:4] = 0.0
        frags[:, 4:6] = side
        frags[:, 6:10] = [1 / dpr, 1 / dpr, 0.0, 1.0]
        painter.resetTransform()
        painter.drawPixmapFragments(*self._frags.drawargs(), stamp)
        painter.setTransform(tr)
