from dataclasses import replace

import numpy as np
import pytest

from coarse_world.drainage import route
from coarse_world.fluvial import History, Parameters, evolve
from coarse_world.grid import Grid
from coarse_world.tectonics import advance, controlled_rift
from test_drainage import strip


def moving_strip(grid, n=3):
    w, drive = controlled_rift(grid)
    drive.velocity_xz[:] = [1, 1]
    history = History(grid, 0, w.elevation())
    for t in range(n):
        trace = {}
        new, _ = advance(grid, w, drive, trace)
        prior = history.cut.copy()
        previous_stock = history.stock.copy()
        history.advance(w, new, drive, trace, 1)
        stock = grid.translate(previous_stock, 1, 1)
        expected = grid.translate(prior, 1, 1) + np.maximum(history.erosion-stock, 0)
        np.testing.assert_allclose(history.cut, expected)
        np.testing.assert_allclose(history.height, new.elevation()-expected+history.stock)
        assert (history.cut > 0).any()
        row = history.rows[-1]
        assert row["mouths"] > 0 and row["offshore"] > 0
        assert row["retired"] == 0
        assert abs(row["residual"]) < 1e-8 and abs(row["stock_error"]) < 1e-8
        w = new
        yield history, w


@pytest.mark.parametrize("grid", [Grid(32, 32), Grid(40, 14)])
def test_persistence(grid):
    list(moving_strip(grid))


def test_basin_delivery():
    h, seeds = strip()
    g = Grid(*h.shape[::-1])
    d = route(h, 0, seeds)
    erosion, deposit, row = evolve(g, h, 0, d, np.zeros_like(h), 1)
    assert erosion[1, 2] == 0 and deposit[1, 2] > 0
    assert row["lakes"] > 0 and row["unresolved"] == 0
    assert row["reaches"] > 0 and row["mouths"] > 0
    assert row["mobilized"] == pytest.approx(row["deposited"]+row["offshore"])
    doubled = replace(Parameters(), erodibility=.012)
    assert evolve(g, h, 0, d, np.zeros_like(h), 1, doubled)[0].sum() > erosion.sum()


def test_flux_can_close_gateway():
    h = np.full((9, 13), 1000.)
    h[4, 1:9] = -1000
    h[4, 5] = -.01
    seeds = np.zeros_like(h, bool)
    seeds[4, 1] = True
    d = route(h, 0, seeds)
    cut, deposit, _ = evolve(Grid(13, 9), h, 0, d, np.zeros_like(h), 1)
    assert d["marine"][4, 7]
    assert h[4, 5]+deposit[4, 5] > 0
    after = route(h-cut+deposit, 0, seeds)["marine"]
    assert after[4, 1] and not after[4, 7] and (h+deposit)[4, 7] < 0


@pytest.mark.parametrize("p", [Parameters(), Parameters.suspended()])
def test_transport_closure_and_repeatability(p):
    grid = Grid(47, 29)
    w, drive = controlled_rift(grid)
    a, b = [History(grid, 0, w.elevation(), p) for _ in range(2)]
    for _ in range(6):
        trace = {}
        new, _ = advance(grid, w, drive, trace)
        for h in (a, b):
            h.advance(w, new, drive, trace, 2)
            gaps = trace["gaps"] > 0
            assert (h.stock[gaps] <= h.deposit[gaps]+1e-8).all()
        np.testing.assert_array_equal(a.height, b.height)
        np.testing.assert_array_equal(a.stock, b.stock)
        w = new
    rock = sum(r["mobilized"]-r["recycled"] for r in a.rows)
    lost = sum(r["retired"]+r["offshore"]+r["unresolved"] for r in a.rows)
    assert rock == pytest.approx(lost+a.stock.sum())


def test_hillslope_flux():
    from coarse_world.fluvial import _creep
    h = np.zeros((8, 11))
    h[0, 0] = 100.
    out, incoming = _creep(h, h < 0, .06)
    assert out[0, 0] == pytest.approx(20)
    assert incoming.sum() == pytest.approx(20)
    assert incoming[-1, -1] == 1
    assert incoming[0, -1] == incoming[-1, 0] == 4
    assert not _creep(h, h > 0, .06)[0].any()


def test_drainage_and_surface_switches(tmp_path, monkeypatch):
    import sys
    from coarse_world.review import main

    def launch(name, *flags):
        folder = tmp_path/name
        monkeypatch.setattr(sys, "argv", ["review", "--out", str(folder), "--seed", "2026",
                                         "--nx", "48", "--nz", "36", "--steps", "3", *flags])
        main()
        with np.load(folder/"t3.npz") as f:
            return dict(f)
    base = launch("base")
    frozen = launch("frozen", "--drainage")
    surface = launch("surface", "--surface", "--suspended", "--creep")
    both = launch("both", "--surface", "--suspended", "--creep", "--drainage")
    assert "marine" not in surface and "marine" in frozen
    assert "cut_m" not in frozen and both["cut_m"].max() > 0
    for k in base:
        np.testing.assert_array_equal(base[k], frozen[k])
    for k in surface:
        np.testing.assert_array_equal(surface[k], both[k])
    np.testing.assert_array_equal(both["tectonic_m"], base["elevation_m"])
