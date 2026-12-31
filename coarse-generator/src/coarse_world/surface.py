"""A periodic test signal for checking geometry, export and rendering."""

import numpy as np

from .grid import Grid


def periodic_noise(grid: Grid, seed, scale_blocks=320_000) -> np.ndarray:
    rng = np.random.default_rng(seed)
    # Frequencies in cycles per block keep features isotropic on rectangles.
    fx = np.fft.rfftfreq(grid.nx, grid.cell_blocks)
    fz = np.fft.fftfreq(grid.nz, grid.cell_blocks)[:, None]
    power = 1 + (fx**2 + fz**2) * scale_blocks**2
    spectrum = np.fft.rfft2(rng.standard_normal(grid.shape))
    spectrum[0, 0] = 0
    field = np.fft.irfft2(spectrum / power, s=grid.shape)
    return field / field.std()


def test_surface(grid: Grid, seed: int) -> np.ndarray:
    return 1650 * periodic_noise(grid, seed) - 550
