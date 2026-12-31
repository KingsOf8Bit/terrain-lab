"""Numerical outputs. Rendering never feeds back into these fields."""

import json
from pathlib import Path

import numpy as np

from .grid import Grid


def write_metadata(out: Path, grid: Grid, seed: int, sea_level: float, **case):
    metadata = {
        "seed": seed,
        "nx": grid.nx,
        "nz": grid.nz,
        "array_axes": ["z", "x"],
        "coordinates": "Cell centers at (index + 0.5) * cell_blocks. +x right, +z down.",
        "cell_blocks": grid.cell_blocks,
        "period_x_blocks": grid.nx * grid.cell_blocks,
        "period_z_blocks": grid.nz * grid.cell_blocks,
        "periodic_axes": ["x", "z"],
        "sea_level_m": sea_level,
        "vertical_units": "meters, elevation positive up, depth positive down from sea level",
        **case,
    }
    (out / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def write_fields(path: Path, elevation: np.ndarray, sea_level: float, **layers):
    np.savez_compressed(
        path,
        elevation_m=elevation,
        depth_m=np.maximum(sea_level - elevation, 0),
        **layers,
    )
