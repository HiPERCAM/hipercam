.. Changes in 2.0.0, started 21/12/2026

.. include:: globals.rst

.. _changes_2.0.0:

Changes in version 2.0.0
************************

Version 2.0.0 replaces PGPLOT with matplotlib throughout the pipeline, and
adds an optional, faster way of drawing the plots of |reduce| and |rtplot|.
This page lists what is new, and what to change when you upgrade from 1.7.1:
most of it matters only if you set up plotting yourself or use |hiper|'s
plotting from your own scripts.

What is new
===========

* **No PGPLOT needed.** Every command plots with matplotlib by default, so a
  plain ``pip install`` gives a working pipeline. PGPLOT can still draw the
  windows of |reduce| and |rtplot| if you have it (see :ref:`plotting`).

* **An optional Qt plot server** for |reduce| and |rtplot|, installed with
  ``pip install "hipercam[qt]"``. It draws in a separate process, so plotting
  never holds up a reduction, and its windows stay up between runs. The new
  command |hplotserver| shows its state, its log, and stops it. See
  :ref:`plot_server`.

* **One real-time viewer.** |rtplot| now has all the features of the
  matplotlib-based |nrtplot|: dark and fringe correction, colour maps,
  profile fits of targets in any CCD with a history of their FWHMs, one-off
  fits with the space bar, and the angle between two targets. |nrtplot| still
  works but is deprecated: it runs |rtplot|.

* **Windows remember where you put them.** |reduce| and |rtplot| store the
  size and position of their windows and open them the same way next time
  (hidden parameter ``memory``), whichever way they are drawn. See
  :ref:`window_memory`.

* **Saving the light curves.** |reduce| can save its light curve plot to a
  file at the end of a run, with the hidden parameter ``lcplotfile`` (e.g.
  ``lcplotfile=lc.pdf``), even with ``lcplot=no``.

* **Summary plots to files.** Commands that make a single plot (e.g. |hist|,
  |makebias|, |pbands|) save it with the hidden parameter ``plotfile`` (e.g.
  ``plotfile=plot.png``), with ``dpi``, ``width`` and ``height``.

* **New command** |checkflags|, which summarises the flags in a |reduce| log.

* Closing the image window of |reduce| or |rtplot| stops the command, and
  ctrl-C ends either of them cleanly.

* An end-to-end test of |reduce| on simulated data, in all its photometry
  modes, run with ``pytest`` (see the README).

Upgrading from 1.7.1
====================

Installation
------------

* PGPLOT and ``trm.pgplot`` are no longer needed, nor is ``trm.utils``.
  matplotlib needs an interactive backend for the commands that show
  windows; the ``qt`` extra provides one (see :doc:`installation`).
* A new install has no Qt plot server, so |reduce| and |rtplot| use
  matplotlib windows until you install ``hipercam[qt]``. An existing install
  that already has ``pyqtgraph`` and a Qt binding uses the plot server.
* |reduce| and |rtplot| can still use PGPLOT: install ``trm.pgplot`` and set
  ``HIPERCAM_PLOT_BACKEND=pgplot``.
* ``aligntool`` needs ``scikit-learn``, which is not installed with
  |hiper|. It says so if it is missing.

Commands
--------

* PGPLOT device names (``1/xs``, ``/null``, ``plot.ps/cps`` ...) are no
  longer accepted anywhere. Parameters that took them have gone:

  * |rtplot|: ``device``, ``width`` and ``height`` become ``imwidth``,
    ``imheight``, ``imxpos`` and ``imypos``; the profile fit window's
    ``fdevice``, ``fwidth`` and ``fheight`` become ``pfwidth``,
    ``pfheight``, ``pfxpos`` and ``pfypos``; and ``fwdevice`` becomes the
    FWHM window's ``fw...`` parameters. New: ``memory`` and ``tupdate``.
    ``nrthresh`` becomes ``nbthresh``.
  * |reduce|: the reduce file's device and size settings give way to the
    parameters ``lcplot``, ``implot`` and ``psfplot``, with ``lc...``,
    ``im...`` and ``psf...`` sizes and positions, ``memory`` and
    ``tupdate``.
  * Summary plots (e.g. |hist|, |makebias|): ``device`` becomes
    ``plotfile``.

* With the default ``memory=yes``, |reduce| and |rtplot| store their
  windows' sizes and positions as defaults. Set ``memory=no`` not to.

Reduce files
------------

Reduce files from 1.7.1 still work. The device and plot size settings they
contain are ignored, with a warning.

Environment variables
---------------------

* ``HIPERCAM_MPL_FSCALE`` becomes ``HIPERCAM_PLOT_FSCALE``, and scales the
  text of every plot.
* ``HIPERCAM_PLOT_BACKEND`` chooses how |reduce| and |rtplot| draw:
  ``auto`` (the default), ``matplotlib``, ``pyqtgraph``, ``pgplot`` or
  ``null`` (no plots), or their short forms ``mpl``, ``qt`` and ``pgp``.

For your own scripts
--------------------

matplotlib drawing has moved from ``hipercam.mpl`` to
``hipercam.plotting.mpl``, with new names, and ``import hipercam`` no
longer gives ``hipercam.mpl``. Use ``from hipercam.plotting import mpl``.

=======================================  ===============================================
1.7.1                                    2.0.0
=======================================  ===============================================
``hipercam.mpl.pWin``                    ``hipercam.plotting.mpl.plot_window``
``hipercam.mpl.pWind``                   ``hipercam.plotting.mpl.plot_window_data``
``hipercam.mpl.pCcd``                    ``hipercam.plotting.mpl.plot_ccd``
``hipercam.mpl.pAper``                   ``hipercam.plotting.mpl.plot_aperture``
``hipercam.mpl.pCcdAper``                ``hipercam.plotting.mpl.plot_ccd_apertures``
``hipercam.mpl.pDefect``                 ``hipercam.plotting.mpl.plot_defect``
``hipercam.mpl.pCcdDefect``              ``hipercam.plotting.mpl.plot_ccd_defects``
``hipercam.mpl.pFringePair``             ``hipercam.plotting.mpl.plot_fringe_pair``
``hipercam.mpl.pCcdFringePair``          ``hipercam.plotting.mpl.plot_ccd_fringe_pairs``
``hipercam.mpl.Params``                  ``hipercam.plotting.style.Params``
``hipercam.mpl.SCALE_FACTOR``            ``hipercam.plotting.style.FSCALE``
``hipercam.core.CIS``, ``CNAMS``         removed: colours are names (see
                                         ``hipercam.plotting.style.COLOURS``),
                                         turned into (r,g,b) by
                                         ``hipercam.plotting.style.rgb``
``hipercam.pgp``                         removed
``hipercam.scripts.nrtplot.Fpar``        ``hipercam.fitting.Pfit``, drawn by
                                         ``hipercam.plotting.mpl.plot_profile_fit``
=======================================  ===============================================

The drawing functions lose their ``artists`` argument, which updated artists
drawn earlier: remove the artists they return and draw again instead. They
draw apertures and defects as |reduce| and |rtplot| do.

Also new:

* ``hipercam.plotting.scaling.intensity_limits(ccd, mode, limits, region)``
  turns the commands' ``iset``, ``plo``, ``phi``, ``ilo`` and ``ihi``
  into the limits of an image's display.
* ``hipercam.plotting.mpl`` has the functions the interactive commands use
  for their figures and windows: ``plot_frame``, ``create_figure``,
  ``store_window`` and others.
* ``hipercam.plotting`` itself is the plotting API that |reduce| and
  |rtplot| use, with which you can draw with any of the backends (see the
  section for developers in :ref:`plotting`).
