"""
Tests of the PGPLOT backend, which draw to a mocked pg module and check the
calls made, or to the fake one of probes.py and check what it recorded. The
real trm.pgplot cannot open a window or write a file everywhere the tests
run, so drawing in a real PGPLOT window is left to checks by hand.
"""

from unittest import mock

import numpy as np
import pytest

pytest.importorskip("trm.pgplot")

import hipercam.plotting.backends.pgplot_ as pgb  # noqa: E402
from hipercam import plotting  # noqa: E402
from hipercam.plotting import primitives, PanelSpec  # noqa: E402
from hipercam.plotting.style import COLOURS, Params, Symbol, LineStyle, rgb  # noqa: E402
from hipercam.tests.plotting.probes import install_fake_pgplot, pgplot_summary  # noqa: E402


def test_colour_indices():
    # hipercam's named colours fill the colour table in order (white 0,
    # black 1: PGPLOT's background and foreground); other colours get the
    # next index, set up once
    calls = []
    fake = mock.MagicMock()
    fake.pgscr.side_effect = lambda ci, r, g, b: calls.append((ci, (r, g, b)))
    with mock.patch.object(pgb, "pg", fake):
        fig = pgb.PgplotFigure("/null", False, 0, 0)
        assert calls == list(enumerate(COLOURS.values()))
        assert (fig._ci("black"), fig._ci("red")) == (1, 2)
        assert fig._ci(COLOURS["red"]) == 2
        assert fig._ci("tab:blue") == len(COLOURS)
        assert fig._ci("tab:blue") == len(COLOURS)
        assert calls[-1] == (len(COLOURS), rgb("tab:blue"))
        assert len(calls) == len(COLOURS) + 1


def test_sizes():
    # sizes in points become PGPLOT character heights and line widths
    assert pgb._ch(10) == 1.0
    assert pgb._mch(5) == 1.0
    # the apertures' width is PGPLOT's 5, as it always was
    assert pgb._lw(Params["aper.lw"]) == 5
    assert pgb._lw(0.1) == 1

    fake = mock.MagicMock()
    with mock.patch.object(pgb, "pg", fake):
        fig = pgb.PgplotFigure("/null", False, 0, 0)
        fig._draw([
            primitives.Text(1, 2, "a", fs=12, bold=True),
            primitives.Markers([1], [2], Symbol.CROSS, ms=7.5),
            primitives.Circle(1, 2, 3, lw=1.8),
        ])
    assert [c.args for c in fake.pgsch.call_args_list] == [(1.2,), (1.5,)]
    assert [c.args for c in fake.pgslw.call_args_list][:3] == [(pgb.BOLD_LW,), (1,), (5,)]


def test_symbols_and_line_styles():
    # every symbol and line style has a PGPLOT number, used when drawing
    assert set(pgb.PG_SYMBOLS) == set(Symbol)
    assert set(pgb.PG_LINE_STYLES) == set(LineStyle)
    fake = mock.MagicMock()
    fake.pgqvp.return_value = (0.1, 0.9, 0.1, 0.9)
    with mock.patch.object(pgb, "pg", fake):
        fig = pgb.PgplotFigure("/null", False, 0, 0)
        fig._draw([
            primitives.Markers([1], [2], Symbol.OPEN_TRIANGLE),
            primitives.Circle(1, 2, 3, ls=LineStyle.DOT_DASH),
        ])
        (panel,) = fig.xy_panels([PanelSpec("Flux", 0, 10, 0, 1)])
        series = panel.series("red")
        series.append([1.0, 2.0], [1.0, 2.0], 0.1, [Symbol.FILLED_CIRCLE, Symbol.CROSS])
        fake.pgpt.reset_mock()
        series._draw(0)
    assert sorted(c.args[2] for c in fake.pgpt.call_args_list) == [5, 17]
    assert mock.call(3) in fake.pgsls.call_args_list


def test_figure_cursor_maps_panels(monkeypatch):
    # pgcurs reports positions in the frame of the starting panel; the
    # figure's cursor maps them to the panel the cursor is over
    fake = install_fake_pgplot(monkeypatch)
    fig = plotting.open_figure("test", (8, 4), backend="pgplot")
    fig.image_panels(["1", "2", "3"], 2, (0.5, 100.5, 0.5, 50.5))
    vx1, vx2, vy1, vy2 = fake.PANEL_VIEWPORT
    sx = 100.0 / (vx2 - vx1)  # data units per panel width
    sy = 50.0 / (vy2 - vy1)

    fake.cursor = (20.0, 30.0, "A")  # the left mouse button
    assert fig.cursor(1.0, 1.0, 0) == (0, 20.0, 30.0, "left")
    # one panel to the right of panel 0 -> panel 1
    fake.cursor = (20.0 + sx, 30.0, "x")
    pid, x, y, key = fig.cursor(1.0, 1.0, 0)
    assert (pid, key) == (1, "x")
    assert (x, y) == pytest.approx((20.0, 30.0), abs=5e-4)
    # one panel down from panel 1 -> panel 3, which does not exist: no change
    fake.cursor = (20.0, 30.0 - sy, "x")
    assert fig.cursor(1.0, 1.0, 1)[0] == 1
    # down and left from panel 1 -> panel 2
    fake.cursor = (20.0 - sx, 30.0 - sy, "x")
    pid, x, y, key = fig.cursor(1.0, 1.0, 1)
    assert pid == 2
    assert (x, y) == pytest.approx((20.0, 30.0), abs=5e-4)
    with pytest.warns(UserWarning):
        plotting.open_figure("test", backend="pgplot").image_panels(
            ["1"], 1, (0.5, 100.5, 0.5, 50.5), cmap="hot"
        )


def test_xy_replot(monkeypatch):
    # new points are drawn on top of the old; changed limits re-draw the
    # panels from scratch, and trimmed points vanish then
    install_fake_pgplot(monkeypatch)
    fig = plotting.open_figure("test", (8, 6), "lc.png", backend="pgplot")
    top, bottom = fig.xy_panels(
        [PanelSpec("Flux", 0, 10, 0, 1, 1.0), PanelSpec("X", 0, 10, -1, 1, 0.5)],
        "Time",
    )
    s = top.series("red", "green")
    s.append(np.arange(5.0), np.linspace(0.1, 0.9, 5), 0.05, Symbol.FILLED_CIRCLE)
    fig.refresh()
    assert s._ndrawn == 5
    assert not fig._dirty
    assert pgplot_summary(fig)["xy"][0]["points"] == 5
    top.set_limits(y2=2.0)
    assert fig._dirty
    s.append([5.0], [1.5], [0.1], [Symbol.CROSS])
    fig.refresh()
    assert not fig._dirty
    assert s._ndrawn == 6
    summary = pgplot_summary(fig)["xy"]
    assert [p["limits"] for p in summary] == [(0, 10, 0, 2.0), (0, 10, -1, 1)]
    assert [p["ylabel"] for p in summary] == ["Flux", "X"]
    assert summary[0]["points"] == 6
    # trimmed points stay drawn until the next re-draw
    s.trim(2.0)
    assert s._ndrawn == 4
    fig.refresh()
    assert pgplot_summary(fig)["xy"][0]["points"] == 6
    top.pan(0.5)
    fig.refresh()
    assert pgplot_summary(fig)["xy"][0]["points"] == 4
    fig.close()
    assert fig._dev.closed
