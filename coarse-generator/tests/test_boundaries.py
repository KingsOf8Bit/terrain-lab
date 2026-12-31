from dataclasses import replace

import numpy as np
import pytest

from coarse_world.boundaries import REPAIR
from coarse_world.grid import Grid
from coarse_world.subduction import Subduction
from coarse_world.tectonics import advance, controlled_rift


@pytest.mark.parametrize("grid", [Grid(72, 48), Grid(64, 64)])
@pytest.mark.parametrize("mixed", [False, True])
def test_tangential_motion_with_raster_overlap(grid, mixed):
    old, forcing = controlled_rift(grid)
    z, x = np.indices(grid.shape)
    # One-cell stair steps on a vertical interface create real raster overlaps
    # even though relative motion is parallel to the resolved boundary.
    old.plate_id[:] = (x - (z % 4 < 2)) % grid.nx < grid.nx // 2
    old.crust_type[:] = old.plate_id if mixed else 1
    old.thickness_m[:] = np.where(old.crust_type, 36000, 7000)
    forcing = replace(forcing, subduction=Subduction(), velocity_xz=np.array([[0, 1], [0, -1]]))
    trace = {}
    new, b = advance(grid, old, forcing, trace)
    assert b["overlap_cells"] > 0
    assert b["numerical_fills"] == b["gaps"] > 0
    assert b["merged_continental"] == b["ocean_births"] == 0
    assert not trace["converging_sources"].any()
    assert not new.uplift_m.any() and not new.extension.any()
    assert b["numerical_removals"] == b["removed"] > 0
    assert b["subducted"] == b["collision"] == b["unsupported"] == 0
    assert not new.trench_m.any() and not new.belt_m.any()
    np.testing.assert_array_equal(new.thickness_m, np.where(new.crust_type, 36000, 7000))
    assert np.all(new.birth_source[trace["repair"]] == REPAIR)


@pytest.mark.parametrize("direction", [-1, 1])
@pytest.mark.parametrize("grid", [Grid(80, 80), Grid(96, 55)])
def test_subduction_polarity_offset_and_seam(grid, direction):
    old, forcing = controlled_rift(grid)
    z, x = np.indices(grid.shape)
    # Continental side begins at x = 0. Ocean advances across the cut.
    land = (x * direction) % grid.nx < grid.nx // 2
    old.crust_type[:] = land
    old.plate_id[:] = land
    old.thickness_m[:] = np.where(land, 36_000, 7000)
    params = Subduction(trench_depth_m=1200, trench_offset=4, trench_width=1,
                        belt_height_m=1900, belt_offset=12, belt_width=3)
    forcing = replace(forcing, velocity_xz=np.array([[direction, 0], [0, 0]]),
                      subduction=params)
    def shift(a):
        return grid.translate(a, 29, -11)

    shifted = replace(old, **{k: shift(a) for k, a in vars(old).items() if k != "step"})
    shifted_forcing = replace(forcing, site_id=shift(forcing.site_id),
                              ridge_thickness_m=shift(forcing.ridge_thickness_m))
    for _ in range(3):
        trace, shifted_trace = {}, {}
        new, b = advance(grid, old, forcing, trace)
        shifted, other = advance(grid, shifted, shifted_forcing, shifted_trace)
        off, baseline = advance(grid, old, replace(forcing, subduction=None))
        assert b == pytest.approx(other, abs=1e-7, rel=1e-12)
        for key, arr in vars(new).items():
            if key != "step":
                np.testing.assert_array_equal(shift(arr), getattr(shifted, key))
        for key in trace:
            np.testing.assert_array_equal(shift(trace[key]), shifted_trace[key])
        assert b["subducted"] == b["removed"] == grid.nz == baseline["unsupported"]
        assert b["subducted_thickness_m"] == 7000 * grid.nz
        assert b["numerical_removals"] == b["collision"] == b["unsupported"] == 0
        assert np.all(trace["downgoing_plate"][:, -direction] == 0)
        assert np.all(trace["overriding_plate"][:, -direction] == 1)
        assert np.all(trace["boundary_type"][:, 0] == 4)
        assert not np.isin(old.crust_id[:, -direction], new.crust_id).any()
        assert not new.uplift_m.any()
        assert np.all(new.trench_m[land] == 0) and np.all(new.belt_m[~land] == 0)
        assert np.all(new.trench_m[:, -4 * direction] == -1200)
        assert np.all(new.belt_m[:, 12 * direction] == 1900)
        np.testing.assert_allclose(new.elevation() - off.elevation(),
                                   new.trench_m + new.belt_m, atol=1e-9)
        old = new


def test_no_ocean_ocean_arcs():
    grid = Grid(80, 48)
    old, forcing = controlled_rift(grid)
    old.crust_type[:] = 0
    old.thickness_m[:] = 7000
    new, b = advance(grid, old, replace(forcing, subduction=Subduction()))
    assert b["unsupported"] > 0 and b["subducted"] == 0
    assert not new.trench_m.any() and not new.belt_m.any()
