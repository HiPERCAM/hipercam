"""
The hipercam plot server: draws plots for hipercam programs in its own
process, so that drawing never holds up the programs and windows persist
after they finish.

It is started automatically by hipercam.plotting when first needed:

    python -m hipercam.plotting.qt.server --address PATH --keyfile PATH

It listens on a socket readable only by the user (connections must also
present the key in --keyfile). Each client connection is read by its own
thread, which queues the messages; the GUI thread draws whatever is
queued, merging image updates for the same panel so that if drawing falls
behind, intermediate frames are skipped rather than queued.

The server exits once no program is connected and the user has closed all
its windows.
"""

import argparse
import itertools
import os
import pickle
import signal
import sys
import threading
import time
import traceback
from multiprocessing.connection import Listener

from .protocol import PROTOCOL_VERSION, Outbox, tune_connection

#: seconds to wait without clients or windows before exiting
GRACE = 5.0

#: seconds to wait for a first client before giving up
STARTUP = 60.0


def log(*args):
    print(time.strftime("%Y-%m-%d %H:%M:%S"), *args, flush=True)


class Server:
    def __init__(self, address, family, authkey):
        from pyqtgraph.Qt import QtCore

        from .app import get_app
        from .dispatch import Dispatcher

        self.app = get_app()
        self.app.setQuitOnLastWindowClosed(False)
        self.dispatcher = Dispatcher()
        self.inbox = Outbox()
        self.clients = {}
        self.lock = threading.Lock()
        self.ids = itertools.count(1)
        self.started = time.monotonic()
        self.idle_since = time.monotonic()
        self.ever_connected = False
        self.stopping = False

        class Waker(QtCore.QObject):
            # signals emitted from the client threads, run in the GUI thread
            wake = QtCore.Signal()
            quit = QtCore.Signal()

        self.waker = Waker()
        self.waker.wake.connect(self.drain, QtCore.Qt.ConnectionType.QueuedConnection)
        self.waker.quit.connect(self.app.quit, QtCore.Qt.ConnectionType.QueuedConnection)

        old = os.umask(0o177)
        try:
            self.listener = Listener(address, family=family, authkey=authkey)
        finally:
            os.umask(old)
        self.address = address
        self.family = family

        threading.Thread(target=self.accept_loop, daemon=True).start()

        self.timer = QtCore.QTimer()
        self.timer.timeout.connect(self.check_exit)
        self.timer.start(1000)

    def accept_loop(self):
        while True:
            try:
                conn = self.listener.accept()
            except Exception as err:  # e.g. AuthenticationError
                if self.stopping:
                    return
                log("connection refused:", repr(err))
                time.sleep(0.1)
                continue
            tune_connection(conn)
            cid = next(self.ids)
            with self.lock:
                self.clients[cid] = conn
                self.ever_connected = True
            threading.Thread(target=self.client_loop, args=(cid, conn), daemon=True).start()

    def client_loop(self, cid, conn):
        try:
            while True:
                msg = pickle.loads(conn.recv_bytes())
                op = msg[0]
                if op == "hello":
                    status = "ok" if msg[1] == PROTOCOL_VERSION else "mismatch"
                    self.reply(conn, (status, PROTOCOL_VERSION))
                elif op == "shutdown":
                    log("shutdown requested")
                    self.waker.quit.emit()
                else:
                    self.inbox.put(msg, tag=conn)
                    self.waker.wake.emit()
        except (EOFError, OSError):
            pass
        except Exception:
            log("error reading from client", cid)
            traceback.print_exc()
        finally:
            with self.lock:
                self.clients.pop(cid, None)
                if not self.clients:
                    self.idle_since = time.monotonic()
            try:
                conn.close()
            except OSError:
                pass

    def reply(self, conn, msg):
        try:
            conn.send_bytes(pickle.dumps(msg, protocol=pickle.HIGHEST_PROTOCOL))
        except (OSError, EOFError):
            pass

    def drain(self):
        """Draws everything queued (runs in the GUI thread)."""
        items = self.inbox.get_all()
        if not items:
            return
        for conn, msg in items:
            try:
                self.dispatcher.handle(msg, lambda r, conn=conn: self.reply(conn, r))
            except Exception:
                log("error handling", msg[0])
                traceback.print_exc()
        try:
            self.dispatcher.flush()
        except Exception:
            log("error updating plots")
            traceback.print_exc()

    def check_exit(self):
        with self.lock:
            nclients = len(self.clients)
        now = time.monotonic()
        if nclients or self.dispatcher.visible_windows():
            self.idle_since = now
            return
        if not self.ever_connected and now - self.started < STARTUP:
            return
        if now - self.idle_since > GRACE:
            log("no clients or windows left; exiting")
            self.app.quit()

    def run(self):
        from .client import _exec

        log(f"plot server started, pid {os.getpid()}, listening on {self.address}")
        signal.signal(signal.SIGTERM, lambda *args: self.app.quit())
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        try:
            _exec(self.app)
        finally:
            self.stopping = True
            try:
                self.listener.close()
            except OSError:
                pass
            if self.family == "AF_UNIX":
                try:
                    os.unlink(self.address)
                except OSError:
                    pass
            log("plot server stopped")


def main(argv=None):
    parser = argparse.ArgumentParser(description="hipercam plot server")
    parser.add_argument("--address", help="socket to listen on")
    parser.add_argument("--keyfile", help="file containing the authentication key")
    parser.add_argument(
        "--stop", action="store_true", help="stop the running server (if any) and exit"
    )
    args = parser.parse_args(argv)

    if args.stop:
        from .client import stop_server

        print("plot server stopped" if stop_server() else "no plot server running")
        return

    if not (args.address and args.keyfile):
        parser.error("--address and --keyfile are required")

    family = "AF_PIPE" if sys.platform == "win32" else "AF_UNIX"
    if family == "AF_UNIX" and os.path.exists(args.address):
        # is another server already there?
        from multiprocessing.connection import Client

        with open(args.keyfile, "rb") as fin:
            key = fin.read()
        try:
            Client(args.address, family=family, authkey=key).close()
            log("another plot server is already running; exiting")
            return
        except Exception:
            os.unlink(args.address)

    with open(args.keyfile, "rb") as fin:
        authkey = fin.read()
    Server(args.address, family, authkey).run()


if __name__ == "__main__":
    main()
