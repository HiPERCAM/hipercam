.. The full API of the HiPERCAM code

.. include:: ../globals.rst

Modules
*******

|hiper|'s classes and methods are spread over a number of sub-modules
which group together related components. This pages gives a link to
documentation auto-generated from the in-code documentation. The same
information can be accessed from a terminal using ``pydoc``. A
recurring feature are individual items that can be grouped into a
bunch representing a CCD's-worth of them and then into a
multiple-CCD's worth. Thus you will see this for windows, defects,
apertures, fringe ampltude pairs etc.

Plotting has two parts. :mod:`hipercam.plotting` is the plotting API that
|reduce| and |rtplot| use: ``open_figure`` opens a window (or a file) with
any of the backends, and draws with ``Figure``, ``ImagePanel``, ``XYPanel``
and ``Series`` (see the section for developers in :doc:`../plotting`).
:mod:`hipercam.plotting.mpl` holds the matplotlib functions that the other
commands use, which you can use on your own matplotlib axes, e.g.
``plot_ccd``, ``plot_ccd_apertures`` and ``plot_ccd_defects``.

.. Note::

   There is much more to be added here. TBD.

.. toctree::
   :maxdepth: 1
   :caption: Contents:

   hipercam-ccd
   hipercam-hlog
   hipercam-window
