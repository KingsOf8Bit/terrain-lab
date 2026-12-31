from dataclasses import fields, replace
import json

import numpy as np
import pytest

from coarse_world import main
from coarse_world.grid import Grid
from coarse_world.tectonics import Config, Forcing, World, advance, initialize, simulate


LAYERS = [field.name for field in fields(World) if field.name != "step"]


def test_reproducible_mixed_plates():
    grid = Grid(80, 55)
    frames, forcing, budget = simulate(grid, 19, 8)
    replay, other, repeated_budget = simulate(grid, 19, 8)
    assert budget == repeated_budget
    np.testing.assert_array_equal(forcing.velocity_xz, other.velocity_xz)
    for name, frame in frames.items():
        for layer in LAYERS:
            np.testing.assert_array_equal(getattr(frame, layer), getattr(replay[name], layer))
        np.testing.assert_array_equal(frame.elevation(), replay[name].elevation())

    start = frames["start"]
    assert np.unique(start.plate_id).size == 8
    assert any(np.unique(start.crust_type[start.plate_id == p]).size == 2 for p in range(8))
    different, motion = initialize(grid, 20)
    assert not np.array_equal(start.plate_id, different.plate_id)
    assert not np.array_equal(start.crust_type, different.crust_type)
    assert not np.array_equal(forcing.velocity_xz, motion.velocity_xz)


@pytest.mark.parametrize("grid", [Grid(32, 32), Grid(39, 25)])
def test_diagonal_transport_without_interactions(grid):
    old, forcing = initialize(grid, 4)
    # Translate every plate together. The bottom-right parcel must reach (0, 0).
    motion = replace(forcing, velocity_xz=np.ones_like(forcing.velocity_xz))
    old.uplift_m[-1, -1] = 100
    new, b = advance(grid, old, motion)
    assert b["created"] == b["removed"] == b["overlap_cells"] == 0
    for layer in LAYERS:
        expected = np.roll(getattr(old, layer), (1, 1), axis=(0, 1))
        if layer == "age_steps":
            expected += 1
        if layer == "deformation_age":
            expected += expected >= 0
        np.testing.assert_array_equal(getattr(new, layer), expected)


@pytest.mark.parametrize("grid", [Grid(47, 47), Grid(59, 32)])
def test_parcel_and_thickness_accounting(grid):
    old, forcing = initialize(grid, 31, Config(extension=False, raster_only=True))
    seen = set(old.crust_id.flat)
    for _ in range(12):
        new, b = advance(grid, old, forcing)
        ids = set(new.crust_id.flat)
        assert len(ids) == grid.nx * grid.nz
        lost = ~np.isin(old.crust_id, new.crust_id)
        born = ~np.isin(new.crust_id, old.crust_id)
        assert len(ids - seen) == born.sum() == b["created"] == b["gaps"]
        seen.update(ids)
        assert lost.sum() == b["removed"] == b["created"]
        assert b["removed"] == b["merged_continental"] + b["discarded_oceanic"]
        assert np.all(new.age_steps[born] == 0)
        assert np.all(new.crust_type[born] == 0)
        assert np.all(new.uplift_m[born] == 0)
        assert np.all(new.thickness_m <= 65_000)
        assert b["created_thickness_m"] == pytest.approx(new.thickness_m[born].sum())
        assert b["removed_thickness_m"] == pytest.approx(old.thickness_m[lost].sum())
        merged = old.thickness_m[lost & (old.crust_type == 1)].sum()
        assert merged == pytest.approx(b["redistributed_thickness_m"] + b["cap_loss_m"])
        expected = (old.thickness_m.sum() + b["created_thickness_m"]
                    - b["removed_thickness_m"] + b["redistributed_thickness_m"])
        assert new.thickness_m.sum() == pytest.approx(expected, rel=1e-12)

        # Follow each survivor with its own prescribed velocity.
        z, x = np.where(~lost)
        dx, dz = forcing.velocity_xz[old.plate_id[~lost]].T
        dst = ((z + dz) % grid.nz, (x + dx) % grid.nx)
        for key in ("crust_id", "plate_id", "crust_type"):
            np.testing.assert_array_equal(getattr(new, key)[dst], getattr(old, key)[~lost])
        np.testing.assert_array_equal(new.age_steps[dst], old.age_steps[~lost] + 1)
        gain = new.thickness_m[dst] - old.thickness_m[~lost]
        assert np.all(gain >= 0) and np.all(gain[old.crust_type[~lost] == 0] == 0)
        np.testing.assert_allclose(new.uplift_m[dst] - old.uplift_m[~lost],
                                   0.14 * gain, atol=1e-9)
        old = new


def collision(grid):
    # Two continental strips converge across the x cut and open in the middle.
    z, x = np.indices(grid.shape)
    plates = (x >= grid.nx // 2).astype(np.int16)
    ids = z * grid.nx + x
    world = World(0, plates, ids, 100 + z, np.ones(grid.shape, dtype=np.uint8),
                  34_000.0 + z * 10, np.zeros(grid.shape),
                  np.ones(grid.shape, dtype=np.uint8), np.full(grid.shape, -1), np.zeros(grid.shape))
    forcing = Forcing(np.array([[-1, 1], [1, 1]]), 7000.0 + x + z, ids, extension=False)
    return world, forcing


@pytest.mark.parametrize("grid", [Grid(96, 96), Grid(97, 51)])
def test_continental_collision_and_cut_relocation(grid):
    old, forcing = collision(grid)
    dx, dz = 27, 13
    moved = replace(old, **{k: grid.translate(getattr(old, k), dx, dz) for k in LAYERS})
    shifted = replace(forcing, site_id=grid.translate(forcing.site_id, dx, dz),
                      ridge_thickness_m=grid.translate(forcing.ridge_thickness_m, dx, dz))
    initial = old.elevation()
    for _ in range(5):
        old, b = advance(grid, old, forcing)
        moved, shifted_budget = advance(grid, moved, shifted)
        assert b["merged_continental"] == b["overlap_cells"] == 2 * grid.nz
        assert b["created"] == 2 * grid.nz
        assert b == pytest.approx(shifted_budget, rel=1e-12, abs=1e-7)
        for layer in LAYERS:
            restored = grid.translate(getattr(moved, layer), -dx, -dz)
            np.testing.assert_array_equal(restored, getattr(old, layer))
        np.testing.assert_array_equal(grid.translate(moved.elevation(), -dx, -dz),
                                      old.elevation())
    # Broad thickening on both sides, with an unaffected interior beyond the belt.
    belt = np.arange(-8, 8)
    assert np.all(old.thickness_m[:, belt] > 35_000)
    assert np.all(old.uplift_m[:, belt] > 0)
    assert np.all(old.elevation()[:, belt] > initial[:, belt])
    assert np.all(old.uplift_m[:, 30] == 0)
    assert np.all(old.crust_type[:, grid.nx // 2] == 0)


def test_unsupported_overlaps_and_shear_have_no_uplift():
    grid = Grid(32, 17)
    old, forcing = collision(grid)
    shear = replace(forcing, velocity_xz=np.array([[0, 1], [0, -1]]))
    new, b = advance(grid, old, shear)
    assert b["removed"] == 0 and not new.uplift_m.any()
    for ocean in (old.plate_id == 1, np.ones(grid.shape, dtype=bool)):
        old.crust_type[ocean] = 0
        old.thickness_m[ocean] = 7000
        new, b = advance(grid, old, forcing)
        assert b["discarded_oceanic"] == 2 * grid.nz
        assert b["merged_continental"] == 0 and not new.uplift_m.any()


def test_cli_diagnostics(tmp_path):
    main(["--case", "tectonics", "--nx", "48", "--nz", "32", "--steps", "5",
          "--seed", "7", "--out", str(tmp_path)])
    meta = json.loads((tmp_path / "metadata.json").read_text())
    assert meta["snapshots"] == {"start": 0, "middle": 2, "end": 5}
    assert len(meta["budgets"]) == 5
    for stage in meta["snapshots"]:
        with np.load(tmp_path / f"{stage}.npz") as data:
            assert set(data.files) == {*LAYERS, "elevation_m", "depth_m", "province", "new_ocean", "birth_step"}
            assert all(data[k].shape == (32, 48) for k in data.files)
            np.testing.assert_array_equal(data["depth_m"], np.maximum(-data["elevation_m"], 0))
        assert (tmp_path / f"{stage}_elevation.png").is_file()
    for name in ("plate_id", "crust_type", "age_steps", "uplift_m", "seams", "evolution"):
        assert (tmp_path / f"{name}.png").stat().st_size > 0


def test_three_arrivals_count_two_removals_and_record_cap_loss():
    grid = Grid(12, 8)
    old, forcing = collision(grid)
    old.plate_id[:] = 0
    old.plate_id[1, 0] = 1
    old.plate_id[0, 1] = 2
    old.thickness_m[:] = 65_000
    forcing = replace(forcing, raster_only=True, velocity_xz=np.array([[0, 0], [1, 0], [0, 1]]))
    new, b = advance(grid, old, forcing)
    assert b["overlap_cells"] == 1
    assert b["created"] == b["removed"] == b["merged_continental"] == 2
    assert b["cap_loss_m"] == 130_000
    assert b["redistributed_thickness_m"] == 0
    assert new.crust_id[1, 1] == old.crust_id[1, 1]
    assert np.unique(new.crust_id).size == grid.nx * grid.nz
