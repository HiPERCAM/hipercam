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


def intensity_limits(
    ccd, iset="p", plo=5.0, phi=95.0, ilo=0.0, ihi=1000.0,
    xlo=None, xhi=None, ylo=None, yhi=None,
):
    """Computes the intensity limits for plotting a :class:`CCD`.

    Arguments::

      ccd : CCD
          the CCD

      iset : str
          'p' for percentiles (plo, phi), 'a' for min/max, 'd' for direct
          values (ilo, ihi)

      plo, phi : float
          percentiles if iset == 'p'

      ilo, ihi : float
          intensities if iset == 'd'

      xlo, xhi, ylo, yhi : float | None
          restrict the region used to compute percentiles

    Returns (vmin, vmax). Both are None if iset == 'p' and no pixels lie in
    the region.
    """
    if iset == "p":
        if xlo is not None and xhi is not None and xlo > xhi:
            xlo, xhi = xhi, xlo
        if ylo is not None and yhi is not None and ylo > yhi:
            ylo, yhi = yhi, ylo
        # sampled: plenty for display, and saves tens of milliseconds per
        # CCD for large frames
        vmin, vmax = ccd.percentile((plo, phi), xlo, xhi, ylo, yhi, sample=True)

    elif iset == "a":
        vmin, vmax = ccd.min(), ccd.max()

    elif iset == "d":
        vmin, vmax = ilo, ihi

    else:
        raise ValueError('did not recognise iset = "' + iset + '"')

    return (vmin, vmax)


def get_scale_limits(ccd, mode, limits, region=None):
    """Returns the intensity limits for a CCD based on the given mode.

    Arguments::
        ccd : :class:`CCD`
            The CCD to compute intensity limits for.

        mode : str
            How to set the intensity scale for the images:
                'a' for automatic min/max range
                'd' for direct values (set using `limits`)
                'p' for percentiles (set using `limits`)

        limits : tuple[float, float] | None
            Lower and upper limits for the intensity scaling:
                If mode='d' these are the lower and upper intensity limits
                If mode='p' these are the lower and upper percentiles
                If mode='a' this argument is ignored
            If None, default values are used:
                (0.0, 1000.0) if mode='d'
                (5.0, 95.0) if mode='p'

        region : tuple[int, int, int, int] | None
            The region to consider for computing intensity limits,
            values are (xmin, xmax, ymin, ymax).
            Only used if mode is 'p'. If None, the entire CCD is considered.

    Returns::
        vmin, vmax : tuple[float, float]
            The computed minimum and maximum intensity limits.
    """
    if mode not in ("a", "p", "d"):
        raise ValueError(f"Invalid mode '{mode}'. Must be 'a', 'p', or 'd'.")
    if limits is None:
        if mode == "p":
            limits = (5.0, 95.0)
        elif mode == "d":
            limits = (0.0, 1000.0)
        else:  # mode == "a"
            limits = (None, None)

    if mode == "a":
        # Set intensities from min/max range
        vmin, vmax = ccd.min(), ccd.max()

    elif mode == "d":
        # Set intensities from direct values
        if limits[0] > limits[1]:
            raise ValueError("Lower limit must be less than or equal to upper limit.")
        vmin, vmax = limits[0], limits[1]

    elif mode == "p":
        # Set intensities from percentiles for the given region
        if limits[0] > limits[1]:
            raise ValueError("Lower limit must be less than or equal to upper limit.")
        if limits[0] < 0.0 or limits[1] > 100.0:
            raise ValueError("Percentile limits must be in the range [0, 100].")
        if region is not None:
            xlo, xhi, ylo, yhi = region
        else:
            xlo, xhi, ylo, yhi = None, None, None, None
        if xlo is not None and xhi is not None:
            pxlo = min(xlo, xhi)
            pxhi = max(xlo, xhi)
        else:
            pxlo, pxhi = None, None
        if ylo is not None and yhi is not None:
            pylo = min(ylo, yhi)
            pyhi = max(ylo, yhi)
        else:
            pylo, pyhi = None, None
        vmin, vmax = ccd.percentile(
            (limits[0], limits[1]), pxlo, pxhi, pylo, pyhi, sample=True
        )

    return vmin, vmax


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
