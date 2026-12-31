"""Remnant material and old belt regression tests."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world import drainage, tectonics
from coarse_world.grid import Grid
from coarse_world.volcanism import Construction
from coarse_world.water import distance_to_land
from remnant_cases import arc, series, sites, surface


@pytest.mark.parametrize("grid", [Grid(96, 96), Grid(128, 80)])
def test_arc_carrier_through_corner(grid):
    w, f = arc(grid)
    z, x = sites(grid, f, False)

    def shift(a):
        return grid.translate(a, -int(x[0]), -int(z[0]))

    q = replace(w, **{k: shift(a) for k, a in vars(w).items() if k != "step"})
    moved = replace(f, site_id=shift(f.site_id), ridge_thickness_m=shift(f.ridge_thickness_m))
    h, j = surface(grid, w, 4.), surface(grid, q, 4.)
    tracked = w.crust_id[z, x].item()
    for t in range(1, 21):
        if t == 13:
            f = replace(f, velocity_xz=-np.ones((2, 2), int))
            moved = replace(moved, velocity_xz=f.velocity_xz)
        old, other, tr, u = w, q, {}, {}
        w, _ = tectonics.advance(grid, old, f, tr)
        q, _ = tectonics.advance(grid, other, moved, u)
        h.advance(old, w, f, tr, 2)
        j.advance(other, q, moved, u, 2)
        v = h.volcanism
        for k, a in v.fields().items():
            np.testing.assert_allclose(shift(a), j.volcanism.fields()[k], rtol=0, atol=1e-8)
        np.testing.assert_allclose(shift(h.height), j.height, rtol=0, atol=1e-8)
        assert q.crust_id[-max(t-12, 0), -max(t-12, 0)] == tracked
        np.testing.assert_allclose(h.height, w.elevation(include_arc=False)+v.stock+h.stock,
                                   atol=1e-8, rtol=0)
        assert abs(v.rows[-1]["error"]) < 1e-7
        if t == 12:
            built = v.gross.copy()
            np.testing.assert_allclose(built, w.arc_m*(1-np.exp(-3.)), atol=1e-8)
        if t > 12:
            assert v.rows[-1]["built"] == 0 and not w.arc_m.any()
            np.testing.assert_array_equal(v.gross, grid.translate(built, 12-t, 12-t))


def test_arc_loses_material_only_on_retired_ids():
    g = Grid(72, 48)
    w, f = arc(g)
    h = surface(g, w, 4.)
    # Place old volcanic rock directly on the slab. Its ID retires
    # during convergence, while the opposite spreading centre gets none.
    v = h.volcanism
    v.gross[:, -1] = 300.
    v.cut[:, -1] = 40.
    old, tr = w, {}
    w, _ = tectonics.advance(g, old, f, tr)
    h.advance(old, w, f, tr, 1)
    row = v.rows[-1]
    assert row["retired"] == row["subducted"] == 260*g.nz
    assert not np.any(v.stock[tr["gaps"] > 0])
    assert row["remaining"] == pytest.approx(row["built"]-row["eroded"])


def test_sediment_then_volcanic_rock_then_substrate():
    g = Grid(64, 48)
    w, f = arc(g)
    f = replace(f, velocity_xz=np.zeros((2, 2), int))
    h = surface(g, w, 4.)
    site = (10, 10)
    # Test a finite veneer and an older cut on an exposed bed.
    w.thickness_m[7:14, 7:14] = 20000.
    w.thickness_m[site] += 18000.
    h.volcanism.gross[site] = 2.
    h.stock[site] = 1.
    h.cut[site] = 10.
    old, tr = w, {}
    w, _ = tectonics.advance(g, old, f, tr)
    h.advance(old, w, f, tr, 1)
    assert h.erosion[site] > 3
    assert h.cut[site] == pytest.approx(10+h.erosion[site]-1)
    assert h.volcanism.rows[-1]["eroded"] == 2.
    assert h.volcanism.stock[site] == 0
    assert abs(h.rows[-1]["residual"]) < 1e-7


def test_emergence_cooling_and_shutdown():
    for deep in (False, True):
        for g, w, f, h, tr, b in series(tau=4., deep=deep, end=25 if deep else 96):
            if deep:
                assert h.height.max() < 0
            if w.step == 24:
                volume = h.volcanism.gross.sum()
                assert (h.height.max() > 0) != deep
            if w.step > 24:
                assert h.volcanism.gross.sum() == pytest.approx(volume)
                if w.step == 25 and not deep:
                    assert h.height.max() > 500
                    assert h.volcanism.rows[-1]["eroded"] > 0
                if w.step == 96:
                    assert h.height.max() < 0 and h.volcanism.stock.max() > 4000
        if not deep:
            built = volume
        else:
            assert volume == pytest.approx(built)


def test_docking_moves_coast_off_same_belt():
    for g, w, f, h, tr, b in series(belt=True, end=64):
        if not w.step:
            z, x = sites(g, f, True)
            ids = w.crust_id[z, x]
        pos = g.index(x, z+w.step)
        np.testing.assert_array_equal(w.crust_id[pos], ids)
        if w.step in (32, 42, 64):
            sea = drainage.connected(h.height, 0., drainage.ocean_seed(h.base, 0.))
            distance = distance_to_land(sea)[pos].mean()
            if w.step == 32:
                assert distance < 20 and w.uplift_m[pos].mean() > 1000
            elif w.step == 42:
                assert distance > 45 and b["collision"] > 0
                cut, height = h.cut[pos].copy(), h.height[pos].copy()
            else:
                assert b["collision"] == 0 and not w.belt_m.any()
                assert .14*tr["thickening_m"][pos].max() < .1
                assert w.uplift_m[pos].mean() > 2000
                assert h.cut[pos].mean() > cut.mean() and h.height[pos].mean() < height.mean()


@pytest.mark.parametrize("value", (0, -1, np.inf, np.nan))
def test_invalid_construction(value):
    with pytest.raises(ValueError):
        Construction(Grid(10, 8), value)
