.. Plotting page, started 01/12/2026

.. include:: globals.rst

.. _plotting:

Plot windows
************

|hiper| plots in two ways:

* |reduce| and |rtplot|, which must keep up with data as it arrives, draw
  through ``hipercam.plotting``, described on this page. They use matplotlib
  windows, or a faster plot server if you install the optional Qt plotting
  (see :ref:`plot_server`).
* The interactive and one-off plotting tools, such as |setaper|, |setdefect|,
  |setfringe|, |psfaper|, |hplot|, |ftargets| and aligntool, use matplotlib,
  so you get its usual pan, zoom and save tools. Nothing on this page affects
  them.

Plot windows
============

Each plot window has a title, which also identifies it:

==========================  ====================================================
Window                      Contents
==========================  ====================================================
``reduce: images``          |reduce|'s images, with the apertures
``reduce: PSF residuals``   |reduce|'s PSF photometry residuals
``reduce: light curves``    |reduce|'s light curves, positions, transmission and
                            seeing
``rtplot: images``          |rtplot|'s images
``rtplot: profile fits``    |rtplot|'s profile fits of the targets selected
``rtplot: FWHM history``    |rtplot|'s FWHMs of those targets, frame by frame
==========================  ====================================================

The plot width and height parameters of the commands are in inches; leave them
at 0 to let the program choose.

.. _window_memory:

Window sizes and positions
--------------------------

|reduce| and |rtplot| remember where you put their windows. Each window has
hidden parameters for its size and position (e.g. ``imwidth``,
``imheight``, ``imxpos`` and ``imypos`` for the image window; ``lc...``,
``psf...``, ``fw...`` and ``pf...`` for the others), and with ``memory=yes``,
the default, the commands store each window's size and position in them
when the run ends (including with ctrl-C) or when you close the window. The
next run opens its windows the same way, even after a reboot. With
``memory=no`` nothing is stored. Positions of 0 leave the placing of the
window to the window manager, as on a first run.

What can be remembered depends on how the windows are drawn:

* Qt plot server: size and position. A window that the server still has open
  keeps its current size and position instead, which may be newer.
* matplotlib: the size with any matplotlib backend, and the position with
  the Qt, Tk and wx ones.
* PGPLOT: nothing is stored, as PGPLOT cannot report a window's size, but
  stored or given sizes are used.

On Wayland, programs cannot place their own windows, so only sizes are
remembered there. The stored values work whichever backend draws the
windows, although sizes may come out slightly different, since matplotlib
and Qt turn inches into pixels differently.

Saving the light curves
-----------------------

|reduce| can save its light curves to a file when it ends, with the hidden
parameter ``lcplotfile`` (e.g. ``lcplotfile=lc.pdf``). The type of file is
given by its extension: any that matplotlib writes, such as PNG, PDF, SVG or
EPS. The file is drawn with matplotlib whichever backend draws the windows,
and shows what the light curve window shows at the end, however the run ends
(at the last frame, with ctrl-C, or when the image window is closed). It is
written with ``lcplot=no`` too, for runs without windows. It takes the size of
the light curve window (``lcwidth`` and ``lcheight``) if that is set.
``lcplotfile`` goes back to ``none`` after each run, so that a later run does
not overwrite the file.

The other plots cannot be saved this way: the last image means little on its
own, and |grab| and |hplot| cover saving an image.

matplotlib windows
==================

Unless you install the Qt plotting (see below), the windows are matplotlib
windows, drawn with whichever matplotlib backend is set up (see
:doc:`installation`). With one that cannot show windows, such as Agg on a
machine without a display, nothing is shown.

The windows have matplotlib's toolbar, to pan, zoom and save the plots, but
not its keyboard shortcuts, which would get in the way of the commands' own
keys (e.g. the space bar in |rtplot| for a one-off profile fit). While the
toolbar's pan or zoom is on, clicks pan or zoom rather than select. Closing
the image window of |reduce| or |rtplot| while it runs stops the command;
closing their other windows just stops those plots. The windows close when
the command ends, so it waits at the end until you have closed them (or hit
ctrl-C).

.. _plot_server:

The Qt plot server (optional)
=============================

For faster plots, install the optional Qt plotting, which needs the
``pyqtgraph`` and ``PySide6`` packages::

  pip install "hipercam[qt]"

or ``pip install ".[qt]"`` in a copy of the source. |reduce| and |rtplot|
then use it instead of matplotlib (see `Choosing the plotting backend`_ to
choose for yourself). Any Qt binding supported by pyqtgraph (PyQt5, PyQt6,
PySide6) will do in place of PySide6.

Its windows are drawn by a separate *plot server* process, which the
first command that needs it starts automatically. This has some advantages:

* windows stay up after the command has finished, and the next command
  plotting to the same window (e.g. ``rtplot: images``) re-uses it, keeping its size
  and position;
* the windows stay responsive (you can pan, zoom and resize them) while a
  reduction is busy;
* drawing never holds up a reduction. If plots are produced faster than they
  can be drawn, the server skips intermediate images rather than falling
  behind; light curve points are never skipped.

A command that opens a window with the title of one that is already open
takes it over, so running |rtplot| again re-uses its windows, and two copies
of |rtplot| running at once share them.

You can pan and zoom any plot with the mouse; when a window shows several
CCDs, they pan and zoom together, as do the stacked light curve panels.
Dragging with Shift held zooms to the rectangle drawn, and a double-click
restores the plot's original limits.
Commands can also react to keys pressed over images while they run (e.g.
the space bar in |rtplot| for a one-off profile fit).
Right-click gives a menu which includes exporting the plot to a file. Closing a window
just hides it until a command plots to it again. Closing the image window of
|reduce| or |rtplot| while it runs stops the command; closing their other windows
just stops those plots. The server exits by itself once no command is
using it and all its windows have been closed. The command |hplotserver|
shows whether it is running and which windows it has open
(``hplotserver status``), stops it at once (``hplotserver stop``), and shows
its log (``hplotserver log``).

The server writes a log file, which is the place to look if plots do not
appear. It is called ``hipercam-plot-<user>-<display>.log`` and lives in the
directory given by ``HIPERCAM_PLOT_DIR`` if set, otherwise in
``$XDG_RUNTIME_DIR`` or the system's temporary directory (``python -c "import
tempfile; print(tempfile.gettempdir())"``). The same directory holds the
server's socket and a key file that only you can read, which stops other
users plotting to your windows.

If you install a new version of |hiper| while a server from the old one is
running, the first command to need the server replaces it.

Remote use and headless machines
================================

Over ``ssh -X`` the windows are forwarded like any other X application. The
plot server then runs on the remote machine, with OpenGL switched off
automatically because it tends to be slow or broken over X forwarding.

On machines without a display, set ``HIPERCAM_PLOT_BACKEND=null`` (see
below) to switch plotting off.

Choosing the plotting backend
=============================

The plotting is "pluggable". Four backends are supplied:

``matplotlib`` or ``mpl``
   matplotlib windows, as described above.

``pyqtgraph`` or ``qt``
   The Qt plot server described above, which needs the optional Qt
   plotting (``pip install "hipercam[qt]"``).

``pgplot`` or ``pgp``
   The original PGPLOT plotting. Requires PGPLOT and ``trm.pgplot`` (see the
   README). Use it to get exactly the old behaviour.
   It cannot show colour maps (images are always greyscale), or report keys
   pressed while a command runs. Its windows are numbered in the order they
   are first opened.

``null``
   No plots at all.

To select a backend, set the environment variable ``HIPERCAM_PLOT_BACKEND``,
e.g.::

  export HIPERCAM_PLOT_BACKEND=pgplot

The default, ``auto``, uses the Qt plot server if the Qt plotting is
installed, and matplotlib windows otherwise.

Performance
===========

The plots are meant never to slow a reduction down noticeably, even with
several full-frame CCDs a second:

* With the Qt plot server, drawing happens in another process, in parallel
  with the reduction. The command only copies each image and queues it, and
  never waits for it to be drawn. If images come faster than they can be
  drawn, the server skips the ones it has not yet started on, so the display
  falls behind by at most one frame; light curve points are never skipped.
* Images are sent and drawn at the resolution of the screen, not of the CCD:
  every n-th pixel, as PGPLOT drew them. Zooming in sends the latest image
  again at the finer scale, and at the end the last image is sent in full, so
  that a window left open can still be zoomed into.
* The intensity limits of an image, from percentiles (``iset=p``), are
  worked out from a sample of its pixels, as working them out from every
  pixel of a full frame can take longer than drawing it.
* matplotlib windows redraw only what changes from one frame to the next
  (blitting): the axes are drawn again only when their limits change. With
  ``tkeep`` (or the reduce file's ``xrange``), |reduce|'s light curves show a
  window of time that jumps forward a tenth of its width when the latest
  point reaches its right-hand edge, rather than moving on every frame,
  which would mean drawing everything again each time.
* The Qt plot server draws with OpenGL where that is faster: not on macOS,
  where it is slower than Qt's own drawing, nor over SSH, where it is often
  slow or broken. Set ``HIPERCAM_PLOT_OPENGL`` to ``1`` or ``0`` to compare.

How fast the plots keep up, measured on a Linux desktop (December 2026),
drawing on its screen: frames per second of full-frame |hiper| CCDs
(2048 x 1024 pixels, as four windows), and updates per second of |reduce|'s
light curves (five panels, 10,000 points each):

==========================  ==================  ================================
What is drawn               matplotlib windows  Qt plot server
==========================  ==================  ================================
images of 1 CCD             40 per second       90 per second (sends 370)
images of 5 CCDs            22 per second       60 per second (sends 120)
light curve updates         440 per second      1,400 per second (sends 6,000)
the same, with ``tkeep``    190 per second      800 per second (sends 6,000)
==========================  ==================  ================================

With matplotlib, the command waits while each frame is drawn, so these are
also the most frames a second that it can handle while plotting. With the
plot server, the command only has to send each frame, which it can do at the
rate in brackets, and carries on while the server draws. The server shows
images at the first rate and skips any it cannot keep up with; light curve
points are never skipped, so the server catches up on them later.

To measure the backends on your own machine, run the timing tests of the
source code (see the README's section on running the tests)::

  HIPERCAM_TEST_DISPLAY=1 python -m pytest -m perf hipercam/tests/plotting

Environment variables
=====================

==========================  ====================================================
Variable                    Purpose
==========================  ====================================================
HIPERCAM_PLOT_BACKEND       plotting backend to use (``auto``, ``pyqtgraph``
                            or ``qt``, ``matplotlib`` or ``mpl``, ``pgplot``
                            or ``pgp``, ``null``)
HIPERCAM_PLOT_DIR           directory for the Qt plot server's socket, key and
                            log
HIPERCAM_PLOT_FSCALE        scale factor for all text sizes (default 1)
HIPERCAM_PLOT_OPENGL        ``1`` / ``0`` to force the Qt plot server's OpenGL
                            drawing on / off. By default it is off on macOS
                            (where it is slower) and over SSH, and on
                            elsewhere.
==========================  ====================================================

For developers
==============

Programs open figures with ``hipercam.plotting.open_figure`` and draw through
a small set of classes (``Figure``, ``ImagePanel``, ``XYPanel``, ``Series``)
that take plain data, e.g.::

  from hipercam import plotting

  fig = plotting.open_figure("example", (8, 6))
  panels = fig.image_panels(["CCD 1", "CCD 2"], 2, (xlo, xhi, ylo, yhi))
  vmin, vmax = panels[0].plot_ccd(mccd["1"], "p", (5, 99))
  panels[0].apertures(ccd_aper)
  fig.refresh()

``image_panels`` takes an optional ``cmap``, the name of a matplotlib colour
map (default greyscale, white for low values). ``fig.cursor(x, y)`` waits for
a key press or click over any of the image panels and returns the panel
number, position and key (``"left"``, ``"middle"`` or ``"right"`` for a mouse
button, ``"q"`` if the window is closed); ``fig.events()`` returns, without
waiting, the keys pressed over image panels since it was last called.
``fig.is_open`` turns False once the user has closed the window (PGPLOT
cannot tell, so stays True). ``XYPanel.set_limits``
resets only the axes it is given, and ``XYPanel.pan(dx)`` scrolls the X
range, so neither undoes zooming by the user in the other axis.
``open_figure`` takes the window's title, which identifies it, and optionally
its size in inches; ``default_size`` gives new windows a shape that suits
their plots when no size is given. ``plotfile="lc.png"`` writes the plot to a
file when the figure is closed instead of showing a window. With ``auto``,
as the commands use it, files are drawn with matplotlib, of any type it can
write (PNG, PDF, SVG, PostScript ...). Backends asked for by name write their
own types: PNG or SVG with pyqtgraph, and PNG or PostScript (``.ps``) with
PGPLOT, which new backends can follow. ``backend`` overrides
``HIPERCAM_PLOT_BACKEND``.

Overlays are lists of simple primitives (``hipercam.plotting.primitives``).
New backends implement the classes in ``hipercam.plotting.base`` and are
added to the table of backends in ``hipercam.plotting``. See the module
documentation for details.
