"""
The pyqtgraph plotting backend ('pyqtgraph' in hipercam.plotting). It needs
pyqtgraph and a Qt binding, the optional extra ``hipercam[qt]``.

Internal: not part of hipercam's public API (see :mod:`hipercam.plotting`),
so it may change in any release.

* client.py: the Figure classes used by programs, and the transports that
  deliver their drawing to the plot server or to an in-process Qt host
* server.py: the plot server process
* protocol.py: the messages between them
* dispatch.py, scene.py: the Qt drawing code
* app.py: Qt application set-up, performance options and small helpers

Programs plotting to the screen import only client.py, protocol.py and
app.py, which import Qt only inside the functions that need it.
"""
