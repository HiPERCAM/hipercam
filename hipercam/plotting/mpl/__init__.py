# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
matplotlib plotting, for the static plotting scripts (``hplot``,
``setaper``, ``setdefect``, ``setfringe``, ``psfaper``, the summary plots,
...), and the matplotlib backend of :mod:`hipercam.plotting`. Its modules
are :mod:`.draw` (hipercam's objects on matplotlib axes), :mod:`.windows`
(figures and windows), :mod:`.animation` and :mod:`.backend` (imported
only when the backend is used); the functions the scripts use are imported
here.
"""

from .draw import (
    plot_window,
    plot_window_data,
    plot_ccd,
    plot_aperture,
    plot_ccd_apertures,
    plot_defect,
    plot_ccd_defects,
    plot_fringe_pair,
    plot_ccd_fringe_pairs,
    plot_profile_fit,
    plot_primitives,
)
from .windows import (
    get_window_position,
    set_window_position,
    store_window,
    create_figure,
    plot_frame,
    setup_plot,
    show_or_save,
)
from .animation import (
    AnimationManager,
)

__all__ = [
    "plot_window",
    "plot_window_data",
    "plot_ccd",
    "plot_aperture",
    "plot_ccd_apertures",
    "plot_defect",
    "plot_ccd_defects",
    "plot_fringe_pair",
    "plot_ccd_fringe_pairs",
    "plot_profile_fit",
    "plot_primitives",
    "get_window_position",
    "set_window_position",
    "store_window",
    "create_figure",
    "plot_frame",
    "setup_plot",
    "show_or_save",
    "AnimationManager",
]
