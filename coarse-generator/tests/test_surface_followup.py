"""M16 failures reduced to small toroidal fixtures."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world.drainage import route
from coarse_world.fluvial import History, Parameters, _settle_by_area, evolve
from coarse_world.grid import Grid
from coarse_world.tectonics import advance, controlled_rift


def floor_case(shape):
    h = np.full(shape, -100.)
    h[2:9, 2:9] = 1000.
    h[3:8, 3:8] = -1.
    seeds = np.zeros_like(h, bool)
    seeds[1, 1] = True
    return h, seeds


def linked_case(shape):
    h = np.full(shape, 120.)
    # Three pits on a common floor after merging, two equal outer passes.
    h[4, 1:10] = [-50, 90, 1, 2, -9, 3, -3, 90, -50]
    h[:, 1] = h[:, 9] = -50
    h[0] = -50
    seeds = np.zeros_like(h, bool)
    seeds[4, 1] = True
    return h, seeds


@pytest.mark.parametrize("shape", [(13, 13), (12, 16)])
@pytest.mark.parametrize("case,loss", [(floor_case, 6), (linked_case, 6), (linked_case, 1)])
def test_shifted_floor_and_merged_terminals(shape, case, loss):
    h, seeds = case(shape)
    g = Grid(*shape[::-1])
    p = replace(Parameters.suspended(), loss=loss)
    d = route(h, 0, seeds, loss)
    e, s, row = evolve(g, h, 0, d, h*0, 1, p)
    if case == floor_case:
        assert row["lakes"] > 100
        np.testing.assert_allclose(s[3:8, 3:8], row["lakes"]/25)
    else:
        assert d["basin"][4, 3] == d["basin"][4, 7] == 4*g.nx+5
    for dz, dx in [(-4, -4), (3, -6), (-5, 2)]:
        def move(a):
            return np.roll(a, (dz, dx), axis=(0, 1))
        sites = move(np.arange(h.size).reshape(shape))
        other = route(move(h), 0, move(seeds), loss)
        for k in ("basin", "receiver", "spill_to", "outlet"):
            v = other[k]
            np.testing.assert_array_equal(move(d[k]), np.where(v < 0, -1, sites.ravel()[v]))
        for k in ("runoff", "overflow", "spill_m", "loss", "marine", "lake_depth_m"):
            np.testing.assert_array_equal(move(d[k]), other[k])
        f, placed, _ = evolve(g, move(h), 0, other, h*0, 1, p)
        np.testing.assert_allclose(move(e), f, atol=1e-10)
        np.testing.assert_allclose(move(s), placed, atol=1e-10)


def test_area_settling_redistributes_only_inside_pool():
    space = np.array([0., .25, 2., 10., 3., .5, 1.])
    groups = np.array([0, 1, 1, 1, 2, 2, 3])
    load = np.array([0., 6., 1., 1.])
    got = _settle_by_area(space, groups, load)
    np.testing.assert_allclose(got, [0., .25, 2., 3.75, .5, .5, 1.])
    np.testing.assert_allclose(np.bincount(groups, weights=got), load)


def test_actual_flow_and_storage_after_wrap():
    g = Grid(43, 17)
    w, drive = controlled_rift(g)
    drive.velocity_xz[:] = [-1, 1]
    history = History(g, 0, w.elevation(), Parameters.suspended())
    history.stock[0, 0], history.cut[-1, 0] = 30., 40.
    cut, cover = [np.roll(a, (1, -1), (0, 1)) for a in (history.cut, history.stock)]
    trace = {}
    new, _ = advance(g, w, drive, trace)
    start = new.elevation()-cut+cover
    from coarse_world.drainage import ocean_seed
    seed = ocean_seed(new.elevation(), 0)
    expected = np.zeros(g.shape)
    h = start
    for _ in range(2):
        d = route(h, 0, seed)
        expected += .5*np.where(d["marine"], d["runoff"], 0)
        e, s, _ = evolve(g, h, 0, d, new.seed_province, .5, history.p)
        h = h-e+s
    history.advance(w, new, drive, trace, 2)
    np.testing.assert_allclose(history.height, h, atol=1e-9)
    np.testing.assert_array_equal(history.interval_fields()["mean_mouth"], expected)
    assert history.stock[1, -1] > 0 and history.cut[0, -1] >= 40
    assert all(abs(r["stock_error"]) < 1e-8 for r in history.rows)


def test_multiple_equal_seeds_and_symmetric_fallback():
    from coarse_world.drainage import ocean_seed

    h, _ = floor_case((12, 16))
    move = lambda a: np.roll(a, (-4, -4), (0, 1))
    sites = move(np.arange(h.size).reshape(h.shape))
    np.testing.assert_array_equal(move(ocean_seed(h, 0)), ocean_seed(move(h), 0))
    first = route(h, 0, h < -1)
    second = route(move(h), 0, move(h < -1))
    np.testing.assert_array_equal(move(first["outlet"]), sites.ravel()[second["outlet"]])
    flat = np.zeros_like(h)
    a = route(flat, 0, flat, origin=(0, 0))
    b = route(flat, 0, flat, origin=(-4, -4))
    np.testing.assert_array_equal(move(a["receiver"]), sites.ravel()[b["receiver"]])


def test_full_interval_incision_against_rise():
    from coarse_world.drainage import ocean_seed

    grid = Grid(43, 17)
    old, motion = controlled_rift(grid)
    motion.velocity_xz.fill(0)
    trace = {}
    new, _ = advance(grid, old, motion, trace)
    new.belt_m[:] = 4
    history = History(grid, 0, old.elevation(), replace(Parameters(), major_cells=1))
    h = new.elevation()
    d = route(h, 0, ocean_seed(h, 0))
    prior = ~d["marine"] & (d["lake_depth_m"] == 0) & (d["runoff"]-d["loss"] >= 1)
    history.trunks = prior.copy()
    history.receiver_id = new.crust_id.ravel()[d["receiver"]]
    history.advance(old, new, motion, trace, 2)
    rise = h-old.elevation()
    same = prior & (rise > 1)
    net = history.erosion-history.deposit
    row, sub = history.rows
    assert row["same_link"] == same.sum() > 0
    assert row["net_cut_m"] == pytest.approx(net[same].sum())
    assert row["kept_pace"] == (same & (net >= rise)).sum() > 0
    assert sub["same_link"] == sub["kept_pace"] == 0
