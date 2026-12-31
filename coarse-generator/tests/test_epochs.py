"""Synthetic, opposed pulling edges. No fixture geometry enters initialization."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world.arcs import arc_forcing
from coarse_world.continents import CORE, INHERITED
from coarse_world.epochs import detached, paths, reorganize
from coarse_world.grid import Grid
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, advance, controlled_rift, simulate


def fixture(grid, bridge=False):
    world, forcing = controlled_rift(grid)
    z, x = np.indices(grid.shape)
    u, _ = grid.displacement(x, z)
    world.plate_id[:] = np.where(u < -grid.nx//4, 1, np.where(u >= grid.nx//4, 2, 0))
    world.crust_type[:] = 1
    world.thickness_m[:] = 34000.
    world.seed_province[:] = INHERITED
    world.deformation_age[:] = 30
    world.extension[:] = .1
    if bridge:
        # A resistant through-going connection at z=0.
        world.seed_province[0] = CORE
        world.thickness_m[0] = 40000.
        world.extension[0] = 0.
    velocity = np.array([[0, 1], [-1, 1], [1, 1]])
    return world, replace(forcing, velocity_xz=velocity, subduction=Subduction(),
                          arcs=arc_forcing(grid, world, 3, 13))


@pytest.mark.parametrize("grid", [Grid(80, 80), Grid(100, 59)])
@pytest.mark.parametrize("bridge", [False, True])
def test_tensile_cut_and_bridge_across_both_seams(grid, bridge):
    old, motion = fixture(grid, bridge)
    def shift(a):
        return grid.translate(a, 36, -17)

    moved = replace(old, **{k: shift(a) for k, a in vars(old).items() if k != "step"})
    other = replace(motion, site_id=shift(motion.site_id),
                    ridge_thickness_m=shift(motion.ridge_thickness_m))
    events, replay = [], []
    for step in range(1, 7):
        new, b = advance(grid, old, motion)
        translated, check = advance(grid, moved, other)
        copy = {k: a.copy() for k, a in vars(new).items() if k != "step"}
        motion = reorganize(grid, old, new, motion, 13, events)
        other = reorganize(grid, moved, translated, other, 13, replay)
        assert b == pytest.approx(check, rel=1e-12, abs=1e-7)
        assert b["created"] == b["removed"]
        assert events == replay
        np.testing.assert_array_equal(motion.velocity_xz, other.velocity_xz)
        for k, a in copy.items():
            np.testing.assert_array_equal(shift(getattr(new,k)), getattr(translated,k))
            if k not in ("plate_id", "rift_damage"):
                np.testing.assert_array_equal(a, getattr(new, k))
        if step < 6 or bridge:
            np.testing.assert_array_equal(copy["plate_id"], new.plate_id)
        old, moved = new, translated
    assert np.any(new.rift_damage >= 1)
    splits = [e for e in events if e["kind"] == "split"]
    if bridge:
        assert not splits
        return
    assert len(splits) == 1 and splits[0]["parent"] == 0
    assert splits[0]["daughter"] == 3
    daughter = new.plate_id == 3
    assert daughter.sum() == splits[0]["cells"]
    assert motion.arcs.mean_age[3] == motion.arcs.mean_age[0]
    assert abs(motion.velocity_xz[3, 0]) == 1
    assert motion.velocity_xz[3, 1] == 1
    # Actual relative transport and creation start only on the following step.
    final, b = advance(grid, new, motion)
    z, x = np.where(daughter)
    dst = grid.index(x+motion.velocity_xz[3,0], z+1)
    keep = final.plate_id[dst] == 3
    assert keep.sum() > .8 * len(x)
    np.testing.assert_array_equal(final.crust_id[dst][keep], new.crust_id[daughter][keep])
    np.testing.assert_array_equal(final.age_steps[dst][keep], new.age_steps[daughter][keep]+1)


def test_low_basin_and_nonseparating_cut():
    grid = Grid(80, 48)
    state, _ = fixture(grid)
    state.thickness_m[:] = 15500
    state.extension[:] = 1.
    z = np.arange(grid.nz)
    edges = [np.column_stack((z, np.full_like(z,x))) for x in (65,15)]
    assert detached(state, 0, edges) is None
    # A single meridian does not disconnect the full torus.
    state.plate_id[:] = 0
    state.rift_damage[:, 0] = 1
    assert detached(state, 0, edges) is None
    # Separate old fragments have no common ancestry as a connected body.
    state.plate_id[:, [3,50]] = 1
    assert detached(state, 0, edges) is None


def test_epoch_schedule_and_replay():
    grid = Grid(99, 68)
    logs = [{}, {}]
    config = Config(reorganize=True, subduction=Subduction(), ocean_arcs=True)
    (frames, _, b), (other, _, check) = [
        simulate(grid, 19, 19, config, history=h) for h in logs]
    assert logs[0] == logs[1] and b == check
    states = logs[0]["states"]
    assert any(states[t]["velocity_xz"] != states[t-1]["velocity_xz"] for t in (6,12,18))
    for t, row in enumerate(states):
        vel = np.asarray(row["velocity_xz"])
        assert abs(vel).max() <= 1
        if t % 6:
            assert row["velocity_xz"] == states[t-1]["velocity_xz"]
    trajectory = paths(logs[0])
    for stage, world in frames.items():
        for k, a in vars(world).items():
            np.testing.assert_array_equal(a, getattr(other[stage], k))
        p = world.plate_id
        dx, dz = np.moveaxis(trajectory[world.step,p] - trajectory[world.birth_step,p], -1, 0)
        site = world.crust_id % p.size
        np.testing.assert_array_equal((site%grid.nx + dx)%grid.nx, np.indices(p.shape)[1])
        np.testing.assert_array_equal((site//grid.nx + dz)%grid.nz, np.indices(p.shape)[0])


def test_discontinued_pull_and_sliding_repairs_do_not_split():
    grid = Grid(100, 59)
    old, motion = fixture(grid)
    events = []
    for step in range(1, 7):
        if step == 4:
            assert 0 < old.rift_damage.max() < 1
            motion = replace(motion, velocity_xz=np.tile([0,1], (3,1)))
        new, _ = advance(grid, old, motion)
        motion = reorganize(grid, old, new, motion, 13, events)
        old = new
    assert not old.rift_damage.any() and not events
    # Stepped sliding boundaries create raster holes even in very thin crust.
    old, motion = fixture(grid)
    z, x = np.indices(grid.shape)
    old.plate_id[:] = (x - (z%4 < 2)) % grid.nx < grid.nx//2
    old.thickness_m[:] = 15000
    old.extension[:] = 1.
    motion = replace(motion, velocity_xz=np.array([[0,1], [0,-1], [0,1]]))
    new, b = advance(grid, old, motion)
    assert b["numerical_fills"] > 0
    reorganize(grid, old, new, motion, 13, events)
    assert not new.rift_damage.any()


def test_diagonal_bridge_survives_across_corner():
    grid = Grid(80, 48)
    state, _ = fixture(grid)
    z = np.arange(grid.nz)
    edges = [np.column_stack((z, np.full_like(z,x))) for x in (65,15)]
    # Stagger the failed columns, leaving one diagonal connection
    # between (-1,-1) and (0,0) on the two sides.
    state.rift_damage[:, [-1,0]] = 1.
    state.rift_damage[-1,-1] = state.rift_damage[0,0] = 0.
    assert detached(state, 0, edges) is None
    state.rift_damage[0,0] = 1.
    assert detached(state, 0, edges) is not None
