"""
Tests of the PGPLOT backend. Most draw to a mocked pg module and check the
calls made; the rest render to PGPLOT's PNG driver.
"""

import os
from unittest import mock

import numpy as np
import pytest

pytest.importorskip("trm.pgplot")

import hipercam.plotting.backends.pgplot_ as pgb  # noqa: E402
from hipercam import plotting  # noqa: E402
from hipercam.plotting import primitives, PanelSpec  # noqa: E402
from hipercam.plotting.style import COLOURS, Params, Symbol, LineStyle, rgb  # noqa: E402


@pytest.fixture
def short_names(tmp_path, monkeypatch):
    """PGPLOT silently fails with long file names, so work in a new
    directory with short relative names."""
    monkeypatch.chdir(tmp_path)
    return tmp_path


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


def test_figure_cursor_maps_panels(short_names):
    # pgcurs reports positions in the frame of the starting panel; the
    # figure's cursor maps them to the panel the cursor is over
    fig = plotting.open_figure("test", (8, 4), "c.png", backend="pgplot")
    fig.image_panels(["1", "2", "3"], 2, (0.5, 100.5, 0.5, 50.5))
    vx1, vx2, vy1, vy2 = pgb.pg.pgqvp(0)
    sx = 100.0 / (vx2 - vx1)  # data units per panel width
    sy = 50.0 / (vy2 - vy1)

    def at(x, y):
        return mock.patch.object(pgb.pg, "pgcurs", return_value=(x, y, "a"))

    with at(20.0, 30.0):
        assert fig.cursor(1.0, 1.0, 0) == (0, 20.0, 30.0, "a")
    # one panel to the right of panel 0 -> panel 1
    with at(20.0 + sx, 30.0):
        pid, x, y, key = fig.cursor(1.0, 1.0, 0)
    assert pid == 1
    assert (x, y) == pytest.approx((20.0, 30.0), abs=5e-4)
    # one panel down from panel 1 -> panel 3, which does not exist: no change
    with at(20.0, 30.0 - sy):
        assert fig.cursor(1.0, 1.0, 1)[0] == 1
    # down and left from panel 1 -> panel 2
    with at(20.0 - sx, 30.0 - sy):
        pid, x, y, key = fig.cursor(1.0, 1.0, 1)
    assert pid == 2
    assert (x, y) == pytest.approx((20.0, 30.0), abs=5e-4)
    with pytest.warns(UserWarning):
        plotting.open_figure("test", plotfile="d.png", backend="pgplot").image_panels(
            ["1"], 1, (0.5, 100.5, 0.5, 50.5), cmap="hot"
        )


def test_xy_replot(short_names):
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
    top.set_limits(y2=2.0)
    assert fig._dirty
    s.append([5.0], [1.5], [0.1], [5])
    fig.refresh()
    assert not fig._dirty
    assert s._ndrawn == 6
    s.trim(2.0)
    assert s._ndrawn == 4
    fig.close()
    assert os.path.getsize("lc.png") > 1000
