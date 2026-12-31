"""Replay the three saved review runs. Run explicitly after the CLI smoke tests."""

import json
from pathlib import Path

import numpy as np

from coarse_world.grid import Grid
from coarse_world.tectonics import Config, simulate


def check(seed):
    directory = Path(f"../runs/m3/seed-{seed}")
    meta = json.loads((directory / "metadata.json").read_text())
    frames, forcing, budgets = simulate(Grid(), seed, 24, Config(layout="legacy", collision="legacy", extension=False, raster_only=True))
    assert meta["seed"] == seed and meta["budgets"] == budgets
    assert meta["plate_velocity_cells_per_step_xz"] == forcing.velocity_xz.tolist()
    for name, state in frames.items():
        elevation = state.elevation()
        expected = dict(elevation_m=elevation, depth_m=np.maximum(-elevation, 0),
                        plate_id=state.plate_id, crust_id=state.crust_id,
                        age_steps=state.age_steps, crust_type=state.crust_type,
                        thickness_m=state.thickness_m, uplift_m=state.uplift_m)
        with np.load(directory / f"{name}.npz") as data:
            assert set(data.files) == set(expected)
            for key, array in expected.items():
                assert array.shape == Grid().shape and np.isfinite(array).all()
                np.testing.assert_array_equal(data[key], array)
        assert np.unique(state.crust_id).size == elevation.size
        assert np.unique(state.plate_id).size == 8
        assert np.ptp(elevation, axis=0).min() > 0
    assert all(b["created"] == b["removed"] == b["gaps"] for b in budgets)
    delta = sum(b["created_thickness_m"] - b["removed_thickness_m"]
                + b["redistributed_thickness_m"] for b in budgets)
    np.testing.assert_allclose(frames["start"].thickness_m.sum() + delta,
                               frames["end"].thickness_m.sum(), rtol=1e-12)
    print(f"Seed {seed} matched all three snapshots and balanced the crust budget.")


if __name__ == "__main__":
    for seed in (42, 137, 2026):
        check(seed)
