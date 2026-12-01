"""
The pyqtgraph plotting backend ('pyqtgraph' in hipercam.plotting).

* client.py: the Device classes used by programs, and the transports that
  deliver their drawing to the plot server or to an in-process Qt host
* server.py: the plot server process
* protocol.py: the messages between them
* dispatch.py, scene.py: the Qt drawing code
* app.py: Qt application set-up and performance options

Only client.py and protocol.py are imported by programs plotting to the
screen; they do not import Qt.
"""
