hipercam
========

hipercam is the reduction package for the multi-CCD camera HiPERCAM
built through an ERC Advanced Grant awarded to Vik Dhillon. HiPERCAM
is a multi-CCD high-speed camera for astrophysical research. The
hipercam pipeline can also be used to reduce data from the ULTRACAM
and ULTRASPEC high-speed cameras, and other instruments too.

More information about using the hipercam package can be found in
`the documentation <https://hipercam.github.io/hipercam>`_.

Docker Installation
===================

The easiest way to install hipercam is to create a Docker image. This
is simple and cross-platform, but the image is large (around 2.8GB). To
install via this route, please download the
`dockerfile <https://raw.githubusercontent.com/HiPERCAM/hipercam/refs/heads/master/data/hipercam.dockerfile>`_

Linux
-----

To build the docker image from the docker file, run::

  docker build -t hipercam:latest -f hipercam.dockerfile .

And, to run the image, use::

  docker run -it --rm -v <local-path-to-some-data>:/home/hiperuser/data hipercam:latest

This will mount `<local-path-to-some-data>` in the virtual machine at
`/home/hiperuser/data`. You can then run the pipeline as normal.

MacOS
-----

Installation on Apple Silicon Macs is a little more complicated. The instructions below assume you have a modern
MacOS/Apple Silicon system with Docker Desktop installed.

To build the docker image from the docker file, run::

  docker build -t hipercam:latest --platform linux/amd64 -f hipercam.dockerfile .

And, to run the image, use::

  xhost +
  docker run -it -e DISPLAY=host.docker.internal:0 --platform linux/amd64 --rm -v <local-path-to-some-data>:/home/hiperuser/data hipercam:latest

This will mount `<local-path-to-some-data>` in the virtual machine at
`/home/hiperuser/data`. You can then run the pipeline as normal.

Manual Installation
===================

hipercam is written in Python3; it does not support Python2.x It
relies on multiple third-party packages, as described in the next
section.  Get the hipercam pipeline software itself using::

  git clone https://github.com/HiPERCAM/hipercam.git

This will create a directory; if you are updating then a simple "git
pull" from within this directory should suffice. Change to this
directory and install with::

  pip install . --user

If you have multiple versions of python, then you might need to
specify pip3. If you want a self-contained install, I suggest looking
into using "pipenv".

Plotting is done with matplotlib. The interactive commands such as
``setaper``, ``rtplot`` and ``reduce`` need an interactive matplotlib
backend, ideally Qt. The simplest way to get it is to install hipercam
with its ``qt`` extra::

  pip install ".[qt]" --user

This adds PySide6, a Qt binding which matplotlib's Qt backend uses, and
pyqtgraph, for a faster plot server that ``reduce`` and ``rtplot`` then
use in place of matplotlib windows. Tk (``TkAgg``) works too, without the
extra. Select the matplotlib backend with the line ``backend: QtAgg`` in
your matplotlibrc file (usually ~/.config/matplotlib/matplotlibrc), or by
setting the environment variable ``MPLBACKEND=QtAgg``. PGPLOT is not
needed; it remains available as an option for ``reduce`` and ``rtplot``
(see trm.pgplot below). See the installation section of the documentation
for more details.

Building from Source
====================

You can build the package from source using the standard Python build tools.

Prerequisites
-------------

Make sure you have the required build tools installed::

  pip install build

Basic Build Commands
--------------------

To build a source distribution (tarball)::

  python -m build --sdist

To build a wheel (binary distribution)::

  python -m build --wheel

To build both source and wheel distributions::

  python -m build

For development, you can install the package in editable mode::

  pip install -e .

This will install the package in development mode, so changes to the
source code are immediately reflected without needing to reinstall.

Note: The package includes compiled extensions that need to be built,
so you'll need a C++ compiler and the build dependencies (numpy, pybind11)
available during the build process.

Running the Tests
=================

The tests live in ``hipercam/tests`` and are run with pytest. Install
the package in editable mode along with the test dependencies, then
run pytest from the repository root::

  pip install -e ".[test]"
  python -m pytest

Timings of the plotting backends are left out unless asked for. They
print their numbers at the end rather than checking them::

  python -m pytest -m perf hipercam/tests/plotting

They draw off screen, as all the tests do. To include the time taken by
the display, set ``HIPERCAM_TEST_DISPLAY=1`` when running them; their
windows then flash up on the screen.


Third-Party Modules
===================

These will get automatically installed if necessary by pip, for instance
by using ``pip install . --user``, except for those marked optional, which
are needed only by particular commands or options. Install those if you
need them, by name or, where given, as an extra of hipercam (e.g.
``pip install ".[qt]" --user``).

If something seems amiss, here are details of the third-party packages
which you can either install via pip or by looking for the packages in
your O/S package manager.

  astropy :
         astronomical Python package with lots of useful stuff.

  bottleneck (optional) :
         faster means and medians in shiftadd; numpy's are used without it.

  pybind11 :
         Lightweight C++ binding library used to expose compiled helpers for
         the fitting and support routines. It is needed at the setup stage so
         it may need to be installed before building the package.

  fitsio :
         Provides fairly direct access to FITS through the cfitsio library.
         Has some features that the pure python implementation in astropy
         lacks.

  keyring:
         Used in 'logsearch' to store some passwords safely.

  lacosmic (optional) :
         cosmic-ray removal in rtplot (``fcosmic=yes``, experimental).

  matplotlib :
         standard plotting package for Python. The interactive
         commands also need an interactive backend, ideally Qt (the
         ``qt`` extra's PySide6, or e.g. ``pip install PyQt6``),
         selected with ``backend: QtAgg`` in your matplotlibrc file.

  numpy :
         Python's numerical data package. Highly likely you will have
         it.

  pandas :
         Widely used table-handling module, based on numpy, and again
         quite likely installed already. It is used for some routines
         to do with generation of spreadsheets and logs in the
         pipeline (see also xlsxwriter below).

  photutils (optional, extra ``psf``) :
         PSF photometry in reduce, and psfaper.

  requests :
         http request module. It may well be installed already.

  scikit-learn (optional) :
         needed by aligntool.

  scipy :
         Scientific software for Python, closely linked to numpy.

  sep :
         astronomical source extractor based on Bertin's source extractor.

  reproject (optional) :
         The reproject package implements image reprojection methods
         for astronomical images. You will need it for `shiftadd` to
         work.

  setuptools_scm :
         package to manage version numbers from the git repository

  pyqtgraph, PySide6 (optional, extra ``qt``) :
         the faster plot server for reduce and rtplot, which otherwise
         use matplotlib. Any other Qt binding supported by pyqtgraph
         (PyQt5, PyQt6) works in place of PySide6.

  trm.pgplot (optional) :
         Cython-ised wrapper for PGPLOT which I wrote specifically for
         hipercam although it is entirely independent of it. It is no
         longer needed, but provides an alternative plotting backend
         (set HIPERCAM_PLOT_BACKEND=pgplot).
         PGPLOT itself (F77/C library) must be installed for this to
         work. Once you have PGPLOT, you can get trm.pgplot from my
         github site with::

             git clone https://github.com/trmrsh/trm-pgplot

         trm.pgplot is not to be confused with "ppgplot" which,
         although very similar, is a more hand-crafted version with
         some differences in the calls. Once you have cloned it, you
         can enter trm-pgplot and install with pip, but make sure to
         set the enviroment variable PGPLOT_PNG inside setup.py to
         "true" or "false" first, according to whether you installed
         the PNG drivers with PGPLOT.

  trm.cline :
         handles command line parameters. Available on PyPi.

  websocket-client :
         for talking to the hipercam server.

  xlsxwriter (optional) :
         if you want to use the logging scripts hlogger, the object
         search script logsearch, or build log database tools that
         output xlsx files. Since these are unusual, the software is
         designed to build without insisting on this module.

Contributing
===================
The hipercam pipeline is made for its users, and we welcome contributions of many kinds.
If you notice a bug, or want to request new functionality, please
`raise an issue <https://github.com/HiPERCAM/hipercam/issues>`_ or consider submitting
a `pull request <https://github.com/HiPERCAM/hipercam/pulls>`_.

Further Information
===================

For more information see:

  * `The documentation <https://hipercam.github.io/hipercam>`_

  * `The HiPERCAM pipeline github repository <https://github.com/HiPERCAM/hipercam>`_

Tom Marsh
