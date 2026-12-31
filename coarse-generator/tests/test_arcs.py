from dataclasses import replace

import numpy as np
import pytest

from coarse_world.arcs import arc_forcing
from coarse_world.grid import Grid
from coarse_world.tectonics import Config, advance, controlled_arc, simulate
from coarse_world.subduction import Subduction


def test_control_defaults_to_active_arc():
    frames, _, budgets = simulate(Grid(128, 80), 42, 6, case="ocean-arc")
    assert all(b["ocean_ocean"] == 80 for b in budgets)
    assert frames["end"].arc_m.max() > 0


@pytest.mark.parametrize("grid", [Grid(96, 96), Grid(128, 80)])
@pytest.mark.parametrize("direction", [-1, 1])
def test_arc_across_cut(grid, direction):
    old, motion = controlled_arc(grid, direction=direction)
    # Locally reverse the age contrast without changing the older plate.
    old.age_steps[::4, -direction] = 5
    motion = replace(motion, arcs=arc_forcing(grid, old, 2, 42))

    def shift(a):
        return grid.translate(a, 31, -17)

    moved = replace(old, **{k: shift(a) for k, a in vars(old).items() if k != "step"})
    translated = replace(motion, site_id=shift(motion.site_id),
                         ridge_thickness_m=shift(motion.ridge_thickness_m))
    for _ in range(6):
        t, u = {}, {}
        new, b = advance(grid, old, motion, t)
        moved, other = advance(grid, moved, translated, u)
        assert b == pytest.approx(other, abs=1e-7, rel=1e-12)
        for k, a in vars(new).items():
            if k != "step":
                np.testing.assert_array_equal(shift(a), getattr(moved, k))
        for k, a in t.items():
            np.testing.assert_array_equal(shift(a), u[k])
        np.testing.assert_array_equal(shift(new.elevation()), moved.elevation())
        assert b["removed"] == b["subducted"] == b["ocean_ocean"] == grid.nz
        assert b["spreading_births"] == b["created"] == grid.nz
        assert b["numerical_removals"] == b["collision"] == b["unsupported"] == 0
        assert b["subducted_thickness_m"] == b["ocean_ocean_thickness_m"] == 7000 * grid.nz
        assert new.thickness_m.sum() == old.thickness_m.sum()
        assert np.all(t["boundary_type"][:, 0] == 7)
        assert np.all(t["downgoing_plate"][:, -direction] == 0)
        assert np.all(t["overriding_plate"][:, -direction] == 1)
        retired = t["subducted_id"][t["ocean_ocean_sources"]]
        np.testing.assert_array_equal(retired, old.crust_id[:, -direction])
        assert not np.isin(retired, new.crust_id).any()
        np.testing.assert_array_equal(old.crust_id[:, 0], new.crust_id[:, 0])
        assert not new.belt_m.any() and not new.uplift_m.any()
        assert not new.arc_m[new.plate_id == 0].any()
        assert not new.trench_m[new.plate_id == 1].any()
        assert np.all(new.trench_m.argmin(axis=1) == -3 * direction % grid.nx)
        active = new.arc_m.max(axis=1) > 0
        assert np.all(new.arc_m[active].argmax(axis=1) == 10 * direction % grid.nx)
        old = new
    crest = new.elevation()[:, 10 * direction]
    assert crest.min() < 0 < crest.max()


def test_arc_tie_and_absent_supply():
    grid = Grid(96, 71)
    old, motion = controlled_arc(grid)
    old.age_steps[:] = 70
    arcs = arc_forcing(grid, old, 2, 42)
    motion = replace(motion, arcs=replace(arcs, supply_m=np.zeros_like(arcs.supply_m)))
    for _ in range(3):
        trace = {}
        old, b = advance(grid, old, motion, trace)
        assert b["ocean_ocean"] == grid.nz
        assert np.all(trace["downgoing_plate"][trace["ocean_ocean_sources"]] == 1)
        assert old.trench_m.min() < 0 and not old.arc_m.any()
        assert old.elevation().max() < 0


def test_sliding_oceans_have_no_arc():
    grid = Grid(72, 48)
    old, motion = controlled_arc(grid)
    z, x = np.indices(grid.shape)
    old.plate_id[:] = (x - (z % 4 < 2)) % grid.nx < grid.nx // 2
    motion = replace(motion, velocity_xz=np.array([[0, 1], [0, -1]]))
    new, b = advance(grid, old, motion)
    assert b["numerical_removals"] == b["removed"] > 0
    assert b["ocean_ocean"] == b["subducted"] == 0
    assert not new.arc_m.any() and not new.trench_m.any()


def test_arc_replay_and_initial_conditions():
    grid = Grid(98, 73)
    config = Config(subduction=Subduction(), ocean_arcs=True)
    frames, motion, budgets = simulate(grid, 137, 5, config)
    replay, _, check = simulate(grid, 137, 5, config)
    off, other, _ = simulate(grid, 137, 5, replace(config, ocean_arcs=False))
    assert budgets == check
    assert sum(b["ocean_ocean"] for b in budgets) > 0
    np.testing.assert_array_equal(motion.velocity_xz, other.velocity_xz)
    for k, a in vars(frames["start"]).items():
        np.testing.assert_array_equal(a, getattr(off["start"], k))
        np.testing.assert_array_equal(getattr(frames["end"], k), getattr(replay["end"], k))
