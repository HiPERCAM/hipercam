import os

from trm import cline

from hipercam import plotting
from hipercam.cline import Cline
from hipercam.plotting.qt import client

__all__ = [
    "hplotserver",
]

def hplotserver(args=None):
    """``hplotserver action (nlines)``

    Manages the hipercam plot server, the separate program that draws the
    windows of |reduce| and |rtplot| (with the default 'pyqtgraph' plotting
    backend; see the page on plotting). It starts by itself when a command
    first needs it and stops by itself once no command is using it and all
    its windows have been closed, so this is rarely needed.

    Parameters:

      action : str
         what to do, one of:

           status
              whether a plot server is running, its hipercam version and
              its open windows, and where its log file is

           stop
              stops the plot server, closing its windows; e.g. if a window
              misbehaves. The next command to plot starts a new one.

           log
              where the plot server's log file is, and its last lines: the
              place to look if plots do not appear

      nlines : int [if action == 'log']
         how many lines to show from the end of the log; 0 for all of it
    """

    command, args = cline.script_args(args)

    with Cline("HIPERCAM_ENV", ".hipercam", command, args) as cl:
        cl.register("action", Cline.LOCAL, Cline.PROMPT)
        cl.register("nlines", Cline.LOCAL, Cline.PROMPT)
        cl.set_default("action", "status")
        action = cl.get_value(
            "action", "status, stop or log", "status", lvals=["status", "stop", "log"]
        )
        if action == "log":
            nlines = cl.get_value(
                "nlines", "number of lines to show from the end of the log (0 for all)",
                20, 0
            )

    missing = plotting.missing_modules("pyqtgraph")
    if missing:
        print(
            f"The hipercam plot server is not installed: it needs {' and '.join(missing)}"
            " (pip install 'hipercam[qt]')."
        )
        return

    logfile = client.server_files()[3]

    if action == "stop":
        print("plot server stopped" if client.stop_server() else "no plot server running")

    elif action == "status":
        info = client.server_status()
        if info is None:
            print("no plot server running")
        elif info["protocol"] is None:
            print(
                "a plot server is running but did not answer; stop it with"
                " 'hplotserver stop' and see its log with 'hplotserver log'"
            )
        elif not info["compatible"]:
            print(
                "a plot server from another version of hipercam is running (protocol"
                f" {info['protocol']}, this version uses {client.PROTOCOL_VERSION})."
                " The next command to plot replaces it, or stop it now with"
                " 'hplotserver stop'."
            )
        else:
            print(
                f"plot server running: process {info['pid']}, hipercam"
                f" {info['version']}, protocol {info['protocol']}"
            )
            windows = info["windows"]
            if windows:
                print("open windows:")
                for win in windows:
                    used = " (a command is plotting in it)" if win["in_use"] else ""
                    print(f"  {win['title']}{used}")
            else:
                print("no open windows")
        print(f"log: {logfile}")

    else:
        if not os.path.exists(logfile):
            print(f"no plot server log ({logfile})")
            return
        with open(logfile, errors="replace") as fin:
            lines = fin.readlines()
        print(f"plot server log: {logfile}")
        if not lines:
            print("(empty)")
        elif nlines == 0 or nlines >= len(lines):
            print(f"all {len(lines)} lines:\n")
            print("".join(lines), end="")
        else:
            print(f"last {nlines} of {len(lines)} lines:\n")
            print("".join(lines[-nlines:]), end="")
