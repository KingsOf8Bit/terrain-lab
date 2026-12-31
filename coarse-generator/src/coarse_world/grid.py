"""One period of a rectangular, cell-centered flat world."""

from dataclasses import dataclass
from math import isfinite

import numpy as np


@dataclass(frozen=True)
class Grid:
    nx: int = 512
    nz: int = 512
    cell_blocks: float = 1_335_840 / 512

    def __post_init__(self):
        if min(self.nx, self.nz) < 2:
            raise ValueError("each axis needs at least two cells")
        if not isfinite(self.cell_blocks) or self.cell_blocks <= 0:
            raise ValueError("cell spacing must be finite and positive")

    @property
    def shape(self):
        return self.nz, self.nx

    def index(self, x, z):
        """Return array indices for scalar or array cell coordinates."""
        return z % self.nz, x % self.nx

    def displacement(self, dx, dz):
        """Shortest signed offsets in cells. Half-period ties go negative."""
        return ((dx + self.nx / 2) % self.nx - self.nx / 2,
                (dz + self.nz / 2) % self.nz - self.nz / 2)

    def translate(self, field, dx, dz):
        """Move samples by integer cell offsets across either or both cuts."""
        if field.shape != self.shape:
            raise ValueError("field shape must match (nz, nx)")
        return np.roll(field, (dz, dx), axis=(0, 1))
