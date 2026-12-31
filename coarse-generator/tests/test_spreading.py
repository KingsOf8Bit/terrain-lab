import json

import numpy as np
import pytest

from coarse_world import main
from coarse_world.grid import Grid
from coarse_world.spreading import Crust, advance, initialize, snapshots


@pytest.fixture(params=[Grid(18, 18), Grid(23, 11), Grid(16, 21)])
def grid(request):
    return request.param


def test_id_and_age_cross_each_cut_and_corner(grid):
    ridge = grid.nx // 3
    start = initialize(grid, 5, ridge)
    after = advance(grid, start, ridge)
    # Plate 1 moves left and down. Plate 2 moves right and down.
    for x, z, tx, tz in [
        (0, 2, grid.nx - 1, 3),
        (ridge, grid.nz - 1, ridge + 1, 0),
        (0, grid.nz - 1, grid.nx - 1, 0),
    ]:
        assert after.crust_id[tz, tx] == start.crust_id[z, x]
        assert after.plate_id[tz, tx] == start.plate_id[z, x]
        assert after.age_steps[tz, tx] == start.age_steps[z, x] + 1


def test_every_parcel_from_birth_through_removal(grid):
    ridge = grid.nx // 3
    old = initialize(grid, 17, ridge)
    seen = set(old.crust_id.flat)
    z, x = np.indices(grid.shape)
    rows = np.arange(grid.nz)[:, None]
    opening = ridge + old.ridge.offset_x[:, None]
    for step in range(1, grid.nx + 1):
        sink = (opening + grid.nx // 2) % grid.nx
        keep = (x != (sink - 1) % grid.nx) & (x != sink)
        opening = np.roll(opening, 1, axis=0)
        birth = (rows, (opening + [-1, 0]) % grid.nx)
        new = advance(grid, old, ridge)
        assert new.step == step
        ids = set(new.crust_id.flat)
        assert len(ids) == grid.nx * grid.nz
        assert set(old.crust_id.flat) - ids == set(old.crust_id[~keep])
        births = new.crust_id[birth]
        assert ids - seen == set(births.flat)
        assert len(ids - seen) == 2 * grid.nz
        assert np.all(new.age_steps[birth] == 0)
        assert np.all(new.plate_id[birth] == [1, 2])
        seen.update(ids)

        dx = np.where(old.plate_id == 1, -1, 1)
        dst = ((z[keep] + 1) % grid.nz, (x[keep] + dx[keep]) % grid.nx)
        np.testing.assert_array_equal(new.crust_id[dst], old.crust_id[keep])
        np.testing.assert_array_equal(new.plate_id[dst], old.plate_id[keep])
        np.testing.assert_array_equal(new.age_steps[dst], old.age_steps[keep] + 1)
        np.testing.assert_array_equal(new.buoyancy_m[dst], old.buoyancy_m[keep])
        assert np.all(new.elevation()[dst] < old.elevation()[keep])
        old = new


def test_relocating_cuts_preserves_histories(grid):
    ridge = grid.nx // 3
    for dx, dz in [(-ridge, 4), (grid.nx - ridge - 2, -3), (2, 0), (0, 5)]:
        base = initialize(grid, 10, ridge)
        moved = Crust(0, grid.translate(base.plate_id, dx, dz),
                      grid.translate(base.crust_id, dx, dz),
                      grid.translate(base.age_steps, dx, dz),
                      grid.translate(base.buoyancy_m, dx, dz), base.ridge)
        for _ in range(grid.nx):
            base = advance(grid, base, ridge)
            moved = advance(grid, moved, ridge + dx, origin_z=dz)
            for key in ("plate_id", "crust_id", "age_steps", "buoyancy_m"):
                restored = grid.translate(getattr(moved, key), -dx, -dz)
                np.testing.assert_array_equal(restored, getattr(base, key))


@pytest.mark.parametrize("grid", [Grid(128, 128), Grid(144, 96)])
def test_no_artificial_steps_at_birth_front_or_sink(grid):
    frames = snapshots(grid, 42, 32, grid.nx // 3)
    for state in frames.values():
        h = state.elevation()
        assert np.all(np.ptp(h, axis=0) > 0)
        assert np.ptp(state.buoyancy_m[state.age_steps == 0]) > 0
        # Follow the actual contacts, even when the ridge bends or drifts.
        age_jump = abs(state.age_steps - np.roll(state.age_steps, 1, axis=1))
        assert age_jump.max() <= 1
        jump = abs(h - np.roll(h, 1, axis=1))
        sink = (state.plate_id == 1) & (np.roll(state.plate_id, 1, axis=1) == 2)
        np.testing.assert_array_equal(jump[sink], np.zeros(grid.nz))
        if state.step:
            fresh = state.crust_id >= grid.nx * grid.nz
            contact = fresh != np.roll(fresh, 1, axis=1)
            assert contact.sum() == 2 * grid.nz
            # Contact slopes should be comparable with nearby within-plate slopes.
            adjacent = np.roll(contact, 1, axis=1) | np.roll(contact, -1, axis=1)
            assert jump[contact].mean() < 2 * jump[adjacent].mean()


def test_spreading_cli_round_trip(tmp_path):
    main(["--case", "spreading", "--nx", "45", "--nz", "30", "--seed", "42",
          "--steps", "9", "--out", str(tmp_path)])
    meta = json.loads((tmp_path / "metadata.json").read_text())
    assert meta["snapshots"] == {"start": 0, "middle": 4, "end": 9}
    replay = snapshots(Grid(45, 30), 42, 9, 15)
    for name, frame in replay.items():
        with np.load(tmp_path / f"{name}.npz") as fields:
            for key in ("plate_id", "age_steps", "crust_id", "buoyancy_m"):
                np.testing.assert_array_equal(fields[key], getattr(frame, key))
            opening = np.roll(meta["ridge_before_x_by_row_at_start"], frame.step)
            assert np.all(fields["age_steps"][np.arange(30), opening] == 0)
            np.testing.assert_array_equal(fields["elevation_m"], frame.elevation())
            np.testing.assert_array_equal(fields["depth_m"], -frame.elevation())
        assert (tmp_path / f"{name}_elevation.png").stat().st_size > 0
    assert (tmp_path / "plate_ids.png").stat().st_size > 0
