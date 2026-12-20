"""
Image intensity scaling and conversion of CCDs into plain image data.
"""

from typing import NamedTuple, Any

import numpy as np

try:
    # C++ (hipercam/plotting/display.cpp): multi-threaded, runs without the GIL
    from ._display_cpp import to_levels as _to_levels

except ImportError:  # pragma: no cover - extension not built

    def _to_levels(img, lo, scale):
        v = np.nan_to_num((img - lo) * scale, nan=255.0)
        return np.clip(v, 0.0, 255.0).astype(np.uint8)


__all__ = (
    "intensity_limits", "WindowImage", "CcdImage", "ccd_image", "ccd_levels",
    "level_scale",
)


def intensity_limits(ccd, mode, limits=None, region=None):
    """Computes the intensity limits for plotting a :class:`CCD`.

    Arguments::

      ccd : CCD
          the CCD

      mode : str
          how to set the limits: 'p' for percentiles, 'a' for the minimum
          and maximum, 'd' for direct values

      limits : tuple[float, float] | None
          (lower, upper): percentiles if mode == 'p', intensities if
          mode == 'd', ignored if mode == 'a'. None for the defaults, the
          5th and 95th percentiles, or 0 to 1000. A lower intensity above the
          upper is allowed: backends that can, reverse the colour table (see
          :func:`level_scale`).

      region : tuple[float, float, float, float] | None
          (xlo, xhi, ylo, yhi), the region used to compute percentiles. None
          for the whole CCD, or None in place of any value for no limit on
          that side. The order of each pair does not matter.

    Returns (vmin, vmax). Both are None if mode == 'p' and no pixels lie in
    the region.
    """
    if mode == "p":
        plo, phi = (5.0, 95.0) if limits is None else limits
        xlo, xhi, ylo, yhi = (None,) * 4 if region is None else region
        if xlo is not None and xhi is not None and xlo > xhi:
            xlo, xhi = xhi, xlo
        if ylo is not None and yhi is not None and ylo > yhi:
            ylo, yhi = yhi, ylo
        # sampled: plenty for display, and saves tens of milliseconds per
        # CCD for large frames
        vmin, vmax = ccd.percentile((plo, phi), xlo, xhi, ylo, yhi, sample=True)

    elif mode == "a":
        vmin, vmax = ccd.min(), ccd.max()

    elif mode == "d":
        vmin, vmax = (0.0, 1000.0) if limits is None else limits

    else:
        raise ValueError(f"mode = {mode!r} not recognised: must be 'p', 'a' or 'd'")

    return (vmin, vmax)


class WindowImage(NamedTuple):
    label: str
    # 2D array, [ny, nx], row 0 at the bottom: float32 intensities, or
    # uint8 colour table indices (see ccd_levels)
    data: Any
    extent: tuple  # (left, right, bottom, top) in unbinned pixels


class CcdImage(NamedTuple):
    windows: tuple  # of WindowImage
    nxtot: int
    nytot: int

    def signature(self):
        """Identifies the window layout; images with the same signature can
        reuse the same plot items."""
        return (
            self.nxtot,
            self.nytot,
            tuple((w.label, w.data.shape, w.extent) for w in self.windows),
        )


def ccd_image(ccd, copy=False):
    """Converts a :class:`CCD` into a :class:`CcdImage` of plain arrays.
    If copy is True, the data are copied (as needed if the image is to be
    used later while the CCD might change)."""
    windows = []
    for key, wind in ccd.items():
        if copy:
            data = np.array(wind.data, dtype=np.float32)
        else:
            data = np.asarray(wind.data, dtype=np.float32)
        windows.append(WindowImage(str(key), data, tuple(float(v) for v in wind.extent())))
    return CcdImage(tuple(windows), int(ccd.nxtot), int(ccd.nytot))


def level_scale(vmin, vmax):
    """Returns (lo, scale), as float32, mapping intensities to colour table
    indices: index = (value - lo) * scale, clipped to 0-255, so vmin -> 0,
    vmax -> 255 (vmin > vmax reverses the table). None for either limit (no
    limits could be computed) is treated as (0, 1)."""
    if vmin is None or vmax is None:
        vmin, vmax = 0.0, 1.0
    if vmax == vmin:
        vmax = vmin + 1.0
    return np.float32(vmin), np.float32(255.0 / (float(vmax) - float(vmin)))


def ccd_levels(ccd, vmin, vmax):
    """Converts a :class:`CCD` into a :class:`CcdImage` of colour table
    indices (uint8; see :func:`level_scale`) for the intensity range vmin to
    vmax. This is all a display needs, in a quarter of the bytes of
    :func:`ccd_image`, and the arrays are new (no need to copy)."""
    lo, scale = level_scale(vmin, vmax)
    windows = []
    for key, wind in ccd.items():
        data = _to_levels(np.ascontiguousarray(wind.data, dtype=np.float32), lo, scale)
        windows.append(WindowImage(str(key), data, tuple(float(v) for v in wind.extent())))
    return CcdImage(tuple(windows), int(ccd.nxtot), int(ccd.nytot))
