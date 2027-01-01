"""M20 geometry, sediment, resampling and parcel checks."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world import tectonics
from coarse_world.fluvial import _shelf
from coarse_world.fronts import configure
from coarse_world.grid import Grid

from coasts_fixture import sample
from coasts_metrics import reduce4, straight
from remnant_cases import arc, surface


@pytest.mark.parametrize("grid", [Grid(96, 96), Grid(128, 80)])
def test_shifted_front(grid):
    w, f = arc(grid)
    f = replace(f, arcs=configure(grid, f.arcs, 1103, False, .16, True))

    def shift(a):
        return grid.translate(a, -9, 13)

    q = replace(w, **{k: shift(a) for k, a in vars(w).items() if k != "step"})
    moved = replace(f, site_id=shift(f.site_id), ridge_thickness_m=shift(f.ridge_thickness_m))
    h, j = surface(grid, w, 6.), surface(grid, q, 6.)
    for _ in range(6):
        old, other, tr, u = w, q, {}, {}
        w, _ = tectonics.advance(grid, old, f, tr)
        q, _ = tectonics.advance(grid, other, moved, u)
        h.advance(old, w, f, tr, 1)
        j.advance(other, q, moved, u, 1)
        assert w.arc_m.max() > 0 and w.trench_m.min() < 0
        for a,b in ((w.arc_m,q.arc_m), (w.trench_m,q.trench_m),
                    (h.volcanism.stock,j.volcanism.stock), (h.height,j.height)):
            np.testing.assert_allclose(shift(a), b, rtol=0, atol=1e-8)
        assert abs(h.volcanism.rows[-1]["error"]) < 1e-7


def test_curvature_and_side():
    g = Grid(160, 128)
    d = sample(g, 0., "setback")
    assert d["trench"].std() > .5
    np.testing.assert_allclose(d["arc"]-d["trench"], 13.)
    def rough(mode):
        v = sample(g, 12., mode)["trench"]
        return np.std(np.roll(v, 1)+np.roll(v, -1)-2*v)
    assert rough("fit") < rough("setback") < .6*rough("raw")


def test_settling_reflects_and_preserves_room():
    wet = np.ones((32, 48), bool)
    wet[:, [5, -5]] = False
    load = np.zeros_like(wet, float)
    load[0, 0] = 1000.
    depth = np.full_like(load, 500.)
    stock = _shelf(load, wet, depth)
    assert stock.sum() == pytest.approx(1000*(1-.75**6))
    assert stock[-1,-1] > 0 and not stock[:,5:-4].any()
    shallow = _shelf(load, wet, depth-439)
    assert shallow.max() == 1
    assert not _shelf(load, wet, depth+1000).any()
    move = lambda a: np.roll(a, (4, 7), (0,1))
    np.testing.assert_array_equal(move(stock), _shelf(move(load), move(wet), move(depth)))


def test_wrapped_line_and_means():
    a = np.zeros((32,48))
    a[-6:, 0] = a[:6, 0] = 2000
    assert straight(a)["axis"] == straight(a)["long_cells"] == 12
    assert reduce4(a, 2, 2)[0, 0] == 500
