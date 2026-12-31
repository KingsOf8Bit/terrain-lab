from dataclasses import replace

import numpy as np
import pytest

from coarse_world.continents import ACTIVE, CORE, INHERITED, OCEAN
from coarse_world.diagnostics import land_metrics
from coarse_world.grid import Grid
from coarse_world.tectonics import Config, advance, initialize


@pytest.mark.parametrize("shape", [(15, 15), (12, 19)])
def test_component_crosses_corner_without_winding(shape):
    land = np.zeros(shape, dtype=bool)
    assert land_metrics(land)["largest_share"] == 0
    land[0, 0] = land[-1, -1] = land[-2, -1] = land[6, 6] = True
    result = land_metrics(land)
    assert result["largest_share"] == .75
    assert result["land_fraction"] == 4 / land.size
    assert result["components"] == [
        dict(cells=3, loop_x=False, loop_z=False),
        dict(cells=1, loop_x=False, loop_z=False),
    ]
    assert land_metrics(np.roll(land, (3, 2), axis=(0, 1))) == result


def test_winding_requires_a_closed_path():
    land = np.zeros((11, 19), dtype=bool)
    land[3, :] = True
    assert land_metrics(land)["components"] == [dict(cells=19, loop_x=True, loop_z=False)]
    land[:, 2] = True
    assert land_metrics(land)["components"] == [dict(cells=29, loop_x=True, loop_z=True)]
    assert land_metrics(np.eye(8, dtype=bool))["components"] == [
        dict(cells=8, loop_x=True, loop_z=True)]


def test_layout_is_separate_from_plate_partition():
    grid = Grid(160, 128)
    new, forcing = initialize(grid, 42)
    for config in (Config(layout="legacy"), Config(assemblies=3, fragments=0)):
        other, motion = initialize(grid, 42, config)
        np.testing.assert_array_equal(new.plate_id, other.plate_id)
        np.testing.assert_array_equal(forcing.velocity_xz, motion.velocity_xz)
        assert not np.array_equal(new.crust_type, other.crust_type)
    assert np.any(new.seed_province == CORE)
    belt = new.seed_province == INHERITED
    assert belt.any() and np.all(new.deformation_age[belt] > 0)
    assert np.all(new.deformation_age[belt] < new.age_steps[belt])
    assert not np.any(new.province == ACTIVE)


def test_deformation_and_provenance_follow_survivors_and_reset_on_opening():
    grid = Grid(94, 65)
    old, forcing = initialize(grid, 137, Config(extension=False, raster_only=True))
    trace = {}
    for _ in range(4):
        new, budget = advance(grid, old, forcing, trace)
        birth = trace["arrivals"] == 0
        active = trace["thickening_m"] >= 100
        assert birth.sum() == budget["created"]
        assert np.all(new.seed_province[birth] == OCEAN)
        assert np.all(new.deformation_age[birth] == -1)
        np.testing.assert_array_equal(new.province == ACTIVE, active)
        z, x = np.where(~birth)
        dst = z, x
        dx, dz = forcing.velocity_xz[new.plate_id[dst]].T
        src = grid.index(x - dx, z - dz)
        np.testing.assert_array_equal(new.seed_province[dst], old.seed_province[src])
        age = old.deformation_age[src]
        np.testing.assert_array_equal(new.deformation_age[dst],
                                      np.where(active[dst], 0, age + (age >= 0)))
        old = new


def test_inheritance_changes_response_without_changing_transport():
    grid = Grid(90, 75)
    old, forcing = initialize(grid, 42)
    # One isolated collision within an otherwise uniform continental sheet.
    old.plate_id[:] = 0
    old.plate_id[37, 44] = 1
    old.crust_type[:] = 1
    old.thickness_m[:] = 36000
    old.seed_province[:] = CORE
    old.seed_province[37, 47] = INHERITED
    forcing = replace(forcing, raster_only=True, velocity_xz=np.array([[0, 0], [1, 0]]))
    new, _ = advance(grid, old, forcing)
    legacy, _ = advance(grid, old, replace(forcing, collision="legacy"))
    assert new.uplift_m[37, 47] > new.uplift_m[37, 43] > 0
    assert legacy.uplift_m[37, 47] == pytest.approx(legacy.uplift_m[37, 43])
    np.testing.assert_array_equal(new.crust_id, legacy.crust_id)
