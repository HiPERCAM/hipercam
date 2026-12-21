"""
Colour maps for image panels.

Images are normally shown in greyscale, white for low values and black for
high values, as hipercam's PGPLOT plots always have been. Any matplotlib
colour map can be used instead, by name (e.g. 'viridis', 'hot', 'Greys_r').
Colour maps are turned into 256-entry look-up tables here, in the program
that plots, so that the plot server need not import matplotlib.
"""

import numpy as np

__all__ = ("lut", "GREY", "is_default")

#: the standard greyscale: low values white, high values black
GREY = np.repeat(np.linspace(255, 0, 256).round().astype(np.uint8)[:, None], 3, axis=1)

#: names that give the standard greyscale
_DEFAULT = (None, "", "none", "greys", "grey", "gray")


def is_default(cmap):
    """True if 'cmap' means the standard greyscale."""
    return cmap is None or str(cmap).strip().lower() in _DEFAULT


def lut(cmap=None):
    """Look-up table for a colour map: a (256, 3) uint8 array of RGB values,
    lowest image values first. 'cmap' is the name of a matplotlib colour map;
    None, 'none' or 'Greys' give the standard greyscale. Raises ValueError
    for unknown names."""
    if is_default(cmap):
        return GREY
    import matplotlib

    try:
        cm = matplotlib.colormaps[cmap]
    except KeyError:
        raise ValueError(
            f"unknown colour map '{cmap}'; choose from: "
            + ", ".join(sorted(matplotlib.colormaps))
        ) from None
    rgba = cm(np.linspace(0.0, 1.0, 256))
    return (255 * rgba[:, :3]).round().astype(np.uint8)


def to_argb32(table):
    """Converts a (256, 3) uint8 RGB look-up table to opaque ARGB32 values."""
    t = np.asarray(table, dtype=np.uint32)
    return np.uint32(0xFF000000) | (t[:, 0] << 16) | (t[:, 1] << 8) | t[:, 2]
