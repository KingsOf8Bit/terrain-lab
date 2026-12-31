import json

import numpy as np
import pytest
from matplotlib.image import imread

from coarse_world import main
from coarse_world.grid import Grid
from coarse_world.surface import test_surface as generate


def test_default_extent():
    grid = Grid()
    assert grid.shape == (512, 512)
    assert grid.cell_blocks * grid.nx == grid.cell_blocks * grid.nz == 1_335_840


@pytest.mark.parametrize("grid", [Grid(8, 8), Grid(11, 7), Grid(8, 12)])
def test_periods_neighbors_and_corners(grid):
    nx, nz = grid.nx, grid.nz
    assert grid.index(-1, -1) == (nz - 1, nx - 1)
    assert grid.index(nx, nz) == (0, 0)
    assert grid.index(-2 * nx - 1, 3 * nz + 1) == (1, nx - 1)
    assert grid.displacement(nx - 1, 1 - nz) == (-1, 1)
    assert grid.displacement(1 - nx, nz - 1) == (1, -1)

    field = np.arange(nx * nz).reshape(grid.shape)
    for dx, dz in [(1, 0), (0, 1), (1, 1), (-1, -1), (-1, 1), (1, -1)]:
        moved = grid.translate(field, dx, dz)
        for z, x in np.ndindex(grid.shape):
            assert moved[grid.index(x + dx, z + dz)] == field[z, x]
        shifted = grid.translate(field, 3, 2)
        restored = grid.translate(grid.translate(shifted, dx, dz), -3, -2)
        np.testing.assert_array_equal(restored, moved)


@pytest.mark.parametrize("nx,nz", [(24, 24), (35, 21)])
def test_cli_round_trip(tmp_path, nx, nz):
    main(["--seed", "17", "--nx", str(nx), "--nz", str(nz),
          "--cell-blocks", "1250", "--sea-level", "37", "--out", str(tmp_path)])
    meta = json.loads((tmp_path / "metadata.json").read_text())
    assert meta["period_x_blocks"] == nx * 1250
    assert meta["period_z_blocks"] == nz * 1250
    assert meta["seed"] == 17 and meta["sea_level_m"] == 37
    grid = Grid(nx, nz, 1250)
    with np.load(tmp_path / "surface.npz") as fields:
        height = fields["elevation_m"]
        assert height.shape == (nz, nx) and height.dtype.kind == "f"
        assert np.all(np.isfinite(height)) and height.min() < 37 < height.max()
        assert not np.array_equal(height[0], height[-1])
        assert not np.array_equal(height[:, 0], height[:, -1])
        np.testing.assert_array_equal(fields["depth_m"], np.maximum(37 - height, 0))
        np.testing.assert_array_equal(height, generate(grid, 17))
        assert not np.array_equal(height, generate(grid, 18))
    for name in ("elevation", "seams"):
        assert imread(tmp_path / f"{name}.png").std() > 0
