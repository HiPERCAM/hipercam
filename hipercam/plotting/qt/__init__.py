"""
The pyqtgraph plotting backend ('pyqtgraph' in hipercam.plotting).

* client.py: the Device classes used by programs, and the transports that
  deliver their drawing to the plot server or to an in-process Qt host
* server.py: the plot server process
* protocol.py: the messages between them
* dispatch.py, scene.py: the Qt drawing code
* app.py: Qt application set-up, performance options and small helpers

Programs plotting to the screen import only client.py, protocol.py and
app.py, which import Qt only inside the functions that need it.
"""
