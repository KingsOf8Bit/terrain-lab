"""Controlled ocean-floor spreading with integer, one-cell transport."""

from dataclasses import dataclass

import numpy as np

from .grid import Grid
from .surface import periodic_noise
from .transport import Parcels, ocean_elevation, routes


@dataclass(frozen=True)
class Ridge:
    """Prescribed opening in coordinates moving with the common +z drift."""

    offset_x: np.ndarray
    source_m: np.ndarray

    @classmethod
    def create(cls, grid: Grid, seed: int):
        # Long periodic bends keep the same two-plate geometry across the z cut.
        phase = np.random.default_rng(seed).uniform(0, 2 * np.pi, 3)
        angle = np.arange(grid.nz) * (2 * np.pi / grid.nz)
        bend = (0.055 * np.sin(angle + phase[0])
                + 0.020 * np.sin(3 * angle + phase[1])
                + 0.008 * np.sin(6 * angle + phase[2]))
        offsets = np.rint(min(grid.shape) * bend).astype(int)
        # One shared history indexed by along-ridge row and birth step.
        source = 600 * np.tanh(periodic_noise(grid, seed))
        return cls(offsets, source)


@dataclass(frozen=True)
class Crust(Parcels):
    buoyancy_m: np.ndarray
    ridge: Ridge

    def elevation(self):
        # The buoyancy offset travels with a parcel as it cools.
        return ocean_elevation(self.age_steps, self.buoyancy_m)


def initialize(grid: Grid, seed: int, ridge_x: int) -> Crust:
    """Start with the same spreading history that subsequent births follow."""
    if grid.nx < 4:
        raise ValueError("spreading needs at least four columns")
    ridge = Ridge.create(grid, seed)
    z, x = np.indices(grid.shape)
    eastward = (x - ridge_x - ridge.offset_x[:, None]) % grid.nx
    east = eastward < grid.nx // 2
    plates = np.where(east, 2, 1).astype(np.uint8)
    # One column per step on each side, including before step zero.
    ages = np.where(east, eastward, grid.nx - 1 - eastward)
    buoyancy = ridge.source_m[z, -ages]
    return Crust(0, plates, z * grid.nx + x, ages, buoyancy, ridge)


def advance(grid: Grid, crust: Crust, ridge_x: int, origin_z: int = 0) -> Crust:
    """Move old parcels outwards and south. Fill both vacant ridge cells per row.

    origin_z anchors the forcing and row numbering when relocating the cuts.
    Each plate relinquishes its outermost cell per row at the prescribed sink.
    """
    plates = np.empty_like(crust.plate_id)
    ids = np.empty_like(crust.crust_id)
    ages = np.empty_like(crust.age_steps)
    buoyancy = np.empty_like(crust.buoyancy_m)
    ridge = crust.ridge
    step = crust.step + 1
    new = Crust(step, plates, ids, ages, buoyancy, ridge)
    # Follow each ridge row as it drifts, including across the z cut.
    rows = np.arange(grid.nz) + origin_z + crust.step
    first_id = (grid.nx + 2 * crust.step) * grid.nz
    east_width = grid.nx // 2
    for plate, dx, width in [(1, -1, grid.nx - east_width), (2, 1, east_width)]:
        inner = ridge_x + ridge.offset_x - (plate == 1)
        # Omit the distal column from transport. It exits at the sink.
        x = inner[:, None] + dx * np.arange(width - 1)
        src, dst = routes(grid, x, rows[:, None], dx, 1)
        new.carry_from(crust, src, dst)
        buoyancy[dst] = crust.buoyancy_m[src]

        birth = grid.index(inner, rows + 1)
        new.spread(birth, plate, first_id + (plate - 1) * grid.nz + np.arange(grid.nz))
        buoyancy[birth] = ridge.source_m[:, step % grid.nx]

    return new


def snapshots(grid: Grid, seed: int, steps: int, ridge_x: int):
    crust = initialize(grid, seed, ridge_x)
    frames = {"start": crust}
    for step in range(1, steps + 1):
        crust = advance(grid, crust, ridge_x)
        if step == steps // 2:
            frames["middle"] = crust
    frames["end"] = crust
    return frames
