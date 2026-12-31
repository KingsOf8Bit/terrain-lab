"""Integer parcel transport shared by the prescribed ridge and plate worlds."""

from dataclasses import dataclass

import numpy as np


def routes(grid, x, z, dx, dz):
    return grid.index(x, z), grid.index(x + dx, z + dz)


def ocean_elevation(age_steps, buoyancy_m):
    return -4800 + 2600 * np.exp(-age_steps / 75) + buoyancy_m


@dataclass(frozen=True)
class Parcels:
    step: int
    plate_id: np.ndarray
    crust_id: np.ndarray
    age_steps: np.ndarray

    def carry_from(self, old, src, dst, dt=1):
        """Populate surviving parcels after resolving destination conflicts."""
        self.plate_id[dst] = old.plate_id[src]
        self.crust_id[dst] = old.crust_id[src]
        self.age_steps[dst] = old.age_steps[src] + dt

    def spread(self, dst, plates, ids):
        self.plate_id[dst] = plates
        self.crust_id[dst] = ids
        self.age_steps[dst] = 0
