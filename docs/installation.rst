.. Installation guide, started 24/10/2017

.. include:: globals.rst

Getting the software
********************

|hiper| README file
===================

Here is the |hiper| README file which is written in the same markup language
as the rest of these pages.

.. include:: ../README.rst

Updating
========

You should keep the directory 'hipercam' created by the first ``git clone``
command because then it makes updating simple. It becomes a matter of going
to the hipercam directory, pulling the changes from github, and
re-installing::

  cd XXX/YYY/hipercam
  git pull
  python setup.py install --user

(the last line may vary according to how you install it).

Setting up
==========

In order to use the |hiper| pipeline for normal reduction, you just need the
commands in your path. Try typing ``hplot`` (a command) to see if they
are. Apart from this there are a few environment variables to know about.

Connecting to the server
------------------------

If using the pipeline in conjunction with the |hiper| instrument, and you
wish to use your own laptop rather than the dat reduction PC, then you need to
tell it where the server is which you do by setting an environment variable
called HIPERCAM_DEFAULT_URL. Typically I do this in my .cshrc file (C-shell,
use export with bash) with::

  setenv HIPERCAM_DEFAULT_URL 192.168.1.2:8007/

The value here is appropriate if you are connected to the |hiper| private
network via ethernet at the telescope. Note that there is no leading 'http://'
unlike the equivalent in the ULTRACAM pipeline because this address is used
with both http and web sockets and the appropriate prefix is tacked on by
whichever script is being used.  Also note the final '/' on the port number as
in '8007/', which must be there. When setting up for the first time, assuming
that the |hiper| file server is going, then the command |hls| is a good one to start with to see that you are
set up correctly. Correspondingly, try |uls| if running the |hiper| pipeline
with the ULTRACAM server.

Matplotlib-based plots
----------------------

|hiper|'s plots are made with matplotlib, unless you install the optional
Qt plot server for |reduce| and |rtplot| (see :ref:`plotting`). The
interactive commands (e.g. |setaper|, |rtplot|, |hplot| and |reduce|) need
an interactive matplotlib backend:

* **Qt** (``QtAgg``) is recommended. It needs one of the Qt Python bindings.
  Installing |hiper| with its ``qt`` extra (``pip install "hipercam[qt]"``)
  gives you one, PySide6, along with the faster Qt plot server for |reduce|
  and |rtplot|. Otherwise install a binding yourself, e.g. ``pip install
  PyQt6`` (``PyQt5``, ``PySide6`` or ``PySide2`` also work), or a package
  from your system's package manager.
* **Tk** (``TkAgg``) works too, and is often the default as it comes with
  most Python installations.
* Other backends, such as the native macOS one (``macosx``), should work,
  but have had less testing.

If plots do not appear (e.g. the mean level plot in |makebias|), you are
probably using a non-interactive backend. Choose one with the line
``backend: QtAgg`` in your matplotlibrc file, usually
``~/.config/matplotlib/matplotlibrc``, or by setting the environment variable
``MPLBACKEND=QtAgg``. You can check which backend is in use with::

  python -c "import matplotlib; print(matplotlib.get_backend())"

Commands that display an image (e.g. |setaper|, |rtplot| or |reduce|),
remember the size and position of their windows from one run to the next,
unless you set the hidden parameter ``memory=no``. With matplotlib, the size
is remembered with any backend, but the position only with Qt, Tk and wx.
For |reduce| and |rtplot|, which can also use the Qt plot server or PGPLOT,
see :ref:`window_memory`.

Commands that make a single summary plot (e.g. |hist|, |makebias|, |pbands|)
display it by default. To save it to a file instead, set the hidden parameter
``plotfile`` (e.g. ``plotfile=plot.png``), with ``dpi``, ``width`` and
``height`` to control the resolution and size. This works without any
display, e.g. on a remote machine. |reduce| saves its light curves with the
hidden parameter ``lcplotfile`` (see :ref:`plotting`).


Environment variables associated with |hiper|
---------------------------------------------

Here is a summary table of all environment variables associated with
|hiper| and their purpose. If you are simply reducing data at your home
institute, you probably won't need to set any of these.

=======================  ==============================================================
Environment variable     Purpose
=======================  ==============================================================
HIPERCAM_DEFAULT_SOURCE  Sets the default "source". Primarily useful for the instrument
                         control computer.
HIPERCAM_DEFAULT_URL     URL of the |hiper| FileServer on the rack PC to access data
HIPERCAM_ENV             Directory for storage of default parameter files
                         (~/.hipercam by default). Temporary files are stored in a
                         sub-drectory of this called "tmp". Although attempts are made
                         to delete such files, it is worth checking every now an again
                         that it does not contain too much junk.
ULTRACAM_DEFAULT_URL     URL of the ULTRACAM FileServer on the rack PC to access data
HIPERCAM_PLOT_*          Options for the plot windows; see :ref:`plotting`.
=======================  ==============================================================
