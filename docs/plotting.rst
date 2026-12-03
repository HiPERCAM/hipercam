.. Plotting page, started 01/12/2026

.. include:: globals.rst

.. _plotting:

Plot windows and devices
************************

|hiper| plots in two ways:

* |reduce| and |rtplot|, which must keep up with data as it arrives, draw
  through ``hipercam.plotting``, described on this page. Its default backend
  is a fast plot server based on pyqtgraph.
* The interactive and one-off plotting tools, such as |setaper|, |setdefect|,
  |setfringe|, |psfaper|, |hplot|, |ftargets| and aligntool, use matplotlib,
  so you get its usual pan, zoom and save tools. Nothing on this page affects
  them.

Plot devices
============

Plot devices are named as they were when |hiper| used PGPLOT, so existing
reduce files and command lines carry on working:

==================  ===========================================================
Device              Meaning
==================  ===========================================================
``1/xs``            window number 1 (``2/xs`` window 2, and so on; ``/xs`` is
                    the same as ``1/xs``)
``/null``           no plot at all
``lc.png/png``      write the plot to the PNG file ``lc.png`` when the program
                    finishes (``lc.svg/svg`` for SVG)
``lc.ps/cps``       colour PostScript; needs the PGPLOT backend (see below)
==================  ===========================================================

The plot width and height parameters of the commands are in inches; leave them
at 0 to let the program choose.

The plot server
===============

On-screen windows are drawn by a separate *plot server* process, which the
first command that needs it starts automatically. This has some advantages:

* windows stay up after the command has finished, and the next command
  plotting to the same window (e.g. ``1/xs``) re-uses it, keeping its size
  and position;
* the windows stay responsive (you can pan, zoom and resize them) while a
  reduction is busy;
* drawing never holds up a reduction. If plots are produced faster than they
  can be drawn, the server skips intermediate images rather than falling
  behind; light curve points are never skipped.

You can pan and zoom any plot with the mouse; when a window shows several
CCDs, they pan and zoom together, as do the stacked light curve panels.
Dragging with Shift held zooms to the rectangle drawn, and a double-click
restores the plot's original limits.
Commands can also react to keys pressed over images while they run (e.g.
the space bar in |rtplot| for a one-off profile fit).
Right-click gives a menu which includes exporting the plot to a file. Closing a window just hides it until a
command plots to it again. The server exits by itself once no command is
using it and all its windows have been closed. To stop it at once::

  python -m hipercam.plotting.qt.server --stop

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

Over ``ssh -X`` the server runs on the remote machine and its windows are
forwarded like any other X application. OpenGL is switched off automatically
in this case because it tends to be slow or broken over X forwarding.

On machines without a display, use ``/null`` or file devices (PNG/SVG); these
never need a display.

Choosing the plotting backend
=============================

The plotting is "pluggable". Two backends are supplied:

``pyqtgraph`` (default)
   Qt-based plotting as described above. Requires the ``pyqtgraph`` and
   ``PySide6`` packages, which are installed along with |hiper|. Any Qt
   binding supported by pyqtgraph (PyQt5, PyQt6, PySide6) will do.

``pgplot``
   The original PGPLOT plotting. Requires PGPLOT and ``trm.pgplot`` (see the
   README). Use it for PostScript output, or to get exactly the old behaviour.
   It cannot show colour maps (images are always greyscale), or report keys
   pressed while a command runs.

To select a backend, set the environment variable ``HIPERCAM_PLOT_BACKEND``,
e.g.::

  export HIPERCAM_PLOT_BACKEND=pgplot

If pyqtgraph or Qt cannot be imported, |hiper| falls back to PGPLOT
automatically (with a warning).

Environment variables
=====================

==========================  ====================================================
Variable                    Purpose
==========================  ====================================================
HIPERCAM_PLOT_BACKEND       plotting backend to use (``pyqtgraph``, ``pgplot``)
HIPERCAM_PLOT_DIR           directory for the plot server's socket, key and log
HIPERCAM_PLOT_FSCALE        scale factor for all text sizes (default 1)
HIPERCAM_PLOT_OPENGL        ``1`` / ``0`` to force OpenGL drawing on / off. By
                            default it is off on macOS (where it is slower) and
                            over SSH, and on elsewhere.
HIPERCAM_PLOT_VSYNC         ``1`` to sync drawing to the display refresh
                            (default off, for speed)
HIPERCAM_PLOT_EXPERIMENTAL  ``1`` to use pyqtgraph's experimental OpenGL curve
                            drawing (faster but ignores line widths)
HIPERCAM_PLOT_IMAGE         ``pyqtgraph`` to draw images with pyqtgraph's
                            ImageItem instead of hipercam's faster image item
                            (default ``fast``)
HIPERCAM_PLOT_LC            ``lines`` to join light curve points with lines
                            instead of drawing dots (default ``dots``)
HIPERCAM_PLOT_INPROCESS     ``1`` to draw windows in the command's own process
                            rather than the plot server (for debugging). The
                            command then waits for you to close its windows
                            before finishing, unless HIPERCAM_PLOT_NOHOLD=1.
==========================  ====================================================

For developers
==============

Programs open devices with ``hipercam.plotting.open_device`` and draw through
a small set of classes (``Device``, ``ImagePanel``, ``XYPanel``, ``Series``)
that take plain data, e.g.::

  from hipercam import plotting

  dev = plotting.open_device("1/xs", title="example")
  panels = dev.image_panels(["CCD 1", "CCD 2"], 2, xlo, xhi, ylo, yhi)
  vmin, vmax = panels[0].plot_ccd(mccd["1"], "p", 5, 99)
  panels[0].apertures(ccd_aper)
  dev.refresh()

``image_panels`` takes an optional ``cmap``, the name of a matplotlib colour
map (default greyscale, white for low values). ``dev.cursor(x, y)`` waits for
a key press or click over any of the image panels and returns the panel
number, position and key; ``dev.events()`` returns, without waiting, the keys
pressed over image panels since it was last called. ``XYPanel.set_limits``
resets only the axes it is given, and ``XYPanel.pan(dx)`` scrolls the X
range, so neither undoes zooming by the user in the other axis.
``open_device`` takes an optional ``default_size`` (inches) for new windows,
to give them a shape that suits their plots.

Overlays are lists of simple primitives (``hipercam.plotting.primitives``).
New backends implement the classes in ``hipercam.plotting.base`` and are
registered either with ``hipercam.plotting.register_backend`` or through the
``hipercam.plot_backends`` entry point group. See the module documentation for
details.
