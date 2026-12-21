"""Fixtures shared by the plotting tests. The settings that keep every test
off the screen and away from the user's plot server are in the conftest of
hipercam.tests."""

import pytest


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    """A new current directory, which also holds the defaults that scripts
    store (HIPERCAM_ENV)."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HIPERCAM_ENV", str(tmp_path))
    return tmp_path


@pytest.fixture
def inprocess(monkeypatch):
    """Qt windows drawn in the test's own process rather than by a plot
    server, so that the test can look at them. They are closed when the test
    ends: a window left open would keep its own size, and its panels, for
    the next test using its title."""
    pytest.importorskip("pyqtgraph")
    from hipercam.plotting.qt import client

    monkeypatch.setattr(client, "INPROCESS", True)
    yield
    for transport in client._inprocess.values():
        for window in list(transport.dispatcher.windows.values()):
            window.close()


@pytest.fixture
def stored_defaults():
    """A function giving the stored defaults of a command's parameters (in
    HIPERCAM_ENV)."""
    from hipercam.cline import Cline

    def get(command, names):
        with Cline("HIPERCAM_ENV", ".hipercam", command, []) as cl:
            for name in names:
                cl.register(name, Cline.LOCAL, Cline.HIDE)
            return [cl.retrieve_value(name) for name in names]

    return get
