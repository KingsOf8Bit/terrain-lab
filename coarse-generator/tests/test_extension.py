from dataclasses import replace

import numpy as np
import pytest

from coarse_world.boundaries import BREAKUP, SPREADING, STRETCHED
from coarse_world.extension import BREAK_STRAIN, BREAK_THICKNESS_M
from coarse_world.grid import Grid
from coarse_world.tectonics import Config, advance, controlled_rift, initialize, simulate


def test_discontinued_extension_leaves_a_continental_basin():
    grid = Grid(128, 80)
    frames, _, budgets = simulate(grid, 0, 6, case="rift-limited")
    start, middle, end = frames.values()
    x = grid.nx // 2
    assert sum(b["ocean_births"] for b in budgets) == 0
    assert all(b["gaps"] == 0 for b in budgets[2:])
    assert np.all(end.crust_type[:, x] == 1)
    assert np.all(end.thickness_m[:, x] < start.thickness_m[:, x])
    assert np.all(end.elevation()[:, x] < start.elevation()[:, x])
    assert np.all(end.elevation()[:, x] < end.elevation()[:, x+10])
    assert np.all(end.extension[:, x] > 0)
    np.testing.assert_array_equal(end.extension, middle.extension)
    np.testing.assert_array_equal(end.thickness_m, middle.thickness_m)
    assert not end.new_ocean.any()


@pytest.mark.parametrize("grid", [Grid(96, 96), Grid(107, 63)])
def test_breakup_across_cut_and_shifted_control(grid):
    old, forcing = controlled_rift(grid, axis_x=0)
    dx, dz = 24, 11
    def shift(a):
        return grid.translate(a, dx, dz)

    moved = replace(old, **{k: shift(v) for k, v in vars(old).items() if k != "step"})
    translated = replace(forcing, site_id=shift(forcing.site_id),
                         ridge_thickness_m=shift(forcing.ridge_thickness_m))
    for step in range(1, 10):
        trace = {}
        new, b = advance(grid, old, forcing, trace)
        moved, other = advance(grid, moved, translated)
        assert b == pytest.approx(other, abs=1e-7, rel=1e-12)
        for key, array in vars(new).items():
            if key != "step":
                np.testing.assert_array_equal(shift(array), getattr(moved, key))
        np.testing.assert_array_equal(shift(new.elevation()), moved.elevation())
        assert b["gaps"] == 2 * grid.nz == b["removed"]
        assert b["continental_splits"] + b["ocean_births"] == b["gaps"]
        assert b["breakup_cells"] == (2 * grid.nz if step == 4 else 0)
        if step <= 3:
            assert np.all(new.birth_source[:, [-1, 0]] == STRETCHED)
            assert not new.new_ocean.any()
            assert np.all(new.age_steps[:, [-1, 0]] == 250 + step)
            assert np.all(new.extension[:, [-1, 0]] > old.extension[:, [-1, 0]])
        elif step == 4:
            assert np.all(new.birth_source[:, [-1, 0]] == BREAKUP)
            assert np.all(old.extension[trace["breakup"]] >= BREAK_STRAIN)
            assert np.all(old.thickness_m[trace["breakup"]] <= BREAK_THICKNESS_M)
            assert np.all(new.new_ocean[:, [-1, 0]])
            assert np.all(new.age_steps[new.new_ocean] == 0)
        else:
            assert np.all(new.birth_source[:, [-1, 0]] == SPREADING)
            assert np.all(new.birth_source[:, step-4] == BREAKUP)
            assert np.all(new.birth_step[:, step-4] == 4)
            assert np.all(new.age_steps[:, [-2, 1]] == 1)
            assert np.all(new.crust_id[:, 1] == old.crust_id[:, 0])
        old = new


@pytest.mark.parametrize("strain,thickness", [(0.6, 16000), (0.8, 21000)])
def test_both_rupture_conditions_are_required(strain, thickness):
    grid = Grid(64, 36)
    state, forcing = controlled_rift(grid)
    state.extension[:, [-1, 0]] = strain
    state.thickness_m[:, [-1, 0]] = thickness
    new, b = advance(grid, state, forcing)
    assert not new.new_ocean.any()
    assert b["breakup_cells"] == 0


def test_multiplate_split_volume_and_birth_accounting():
    grid = Grid(99, 67)
    old, forcing = initialize(grid, 42)
    splits = 0
    for _ in range(12):
        trace = {}
        new, b = advance(grid, old, forcing, trace)
        vacancy = trace["arrivals"] == 0
        eligible = (old.extension >= BREAK_STRAIN) & (old.thickness_m <= BREAK_THICKNESS_M)
        expected = trace["opening"] & ((old.crust_type == 0) | eligible)
        np.testing.assert_array_equal(expected, vacancy & new.new_ocean)
        assert np.all(new.age_steps[expected] == 0)
        assert np.unique(new.crust_id).size == vacancy.size
        assert b["ocean_births"] + b["continental_splits"] + b["numerical_fills"] == b["removed"]
        splits += b["continental_splits"]
        target = (old.thickness_m.sum() + b["created_thickness_m"]
                  - b["removed_thickness_m"] + b["redistributed_thickness_m"])
        assert new.thickness_m.sum() == pytest.approx(target, rel=1e-12)
        old = new
    assert splits > 0


def test_layout_and_inheritance_switches_do_not_change_motion():
    grid = Grid(85, 69)
    default, forcing = initialize(grid, 137)
    original, original_motion = initialize(grid, 137, Config(layout="assemblies"))
    np.testing.assert_array_equal(default.plate_id, original.plate_id)
    np.testing.assert_array_equal(forcing.velocity_xz, original_motion.velocity_xz)
    assert not np.array_equal(default.crust_type, original.crust_type)
    a, _, _ = simulate(grid, 137, 5)
    b, _, _ = simulate(grid, 137, 5, Config(inheritance=False))
    np.testing.assert_array_equal(a["start"].thickness_m, b["start"].thickness_m)
    np.testing.assert_array_equal(a["end"].crust_id, b["end"].crust_id)
    assert not np.array_equal(a["end"].uplift_m, b["end"].uplift_m)
