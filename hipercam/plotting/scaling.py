"""
Image intensity scaling and conversion of CCDs into plain image data.
"""

from typing import NamedTuple, Any

import numpy as np

__all__ = ("intensity_limits", "WindowImage", "CcdImage", "ccd_image")


def intensity_limits(
    ccd, iset="p", plo=5.0, phi=95.0, dlo=0.0, dhi=1000.0,
    xlo=None, xhi=None, ylo=None, yhi=None,
):
    """Computes the intensity limits for plotting a :class:`CCD`.

    Arguments::

      ccd : CCD
          the CCD

      iset : str
          'p' for percentiles (plo, phi), 'a' for min/max, 'd' for direct
          values (dlo, dhi)

      plo, phi : float
          percentiles if iset == 'p'

      dlo, dhi : float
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
        vmin, vmax = dlo, dhi

    else:
        raise ValueError('did not recognise iset = "' + iset + '"')

    return (vmin, vmax)


class WindowImage(NamedTuple):
    label: str
    data: Any  # 2D float32 array, [ny, nx], row 0 at the bottom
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
