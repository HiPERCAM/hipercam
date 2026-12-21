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
    server, so that the test can look at them."""
    pytest.importorskip("pyqtgraph")
    monkeypatch.setattr("hipercam.plotting.qt.client.INPROCESS", True)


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
