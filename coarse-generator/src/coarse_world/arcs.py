"""Fixed oceanic polarity and periodic variation in volcanic supply."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class OceanArcs:
    mean_age: np.ndarray
    supply_m: np.ndarray  # indexed by fixed site_id, independent of export cuts
    offset: float = 10
    width: float = 2.4
    retreat: np.ndarray | None = None
    permeability: np.ndarray | None = None
    mainland: bool = False
    mainland_window: tuple[float, float] = (.15, 1.2)
    bank_spread: bool = False


def arc_forcing(grid, state, count, seed):
    # Freeze a buoyancy proxy at initialization, so neither new ridge births
    # nor local age reversals can flip polarity along a plate pair.
    ocean = state.crust_type == 0
    samples = np.bincount(state.plate_id[ocean], minlength=count)
    ages = np.bincount(state.plate_id[ocean], weights=state.age_steps[ocean], minlength=count)
    mean_age = ages / np.maximum(samples, 1)
    # A separate periodic field modulates activity at the contact. No relief
    # is assigned without a closing pair. The amplitude ignores local depth.
    rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(7,)))
    noise = rng.standard_normal(grid.shape)
    k2 = np.fft.fftfreq(grid.nz)[:, None]**2 + np.fft.rfftfreq(grid.nx)**2
    smooth = np.fft.irfft2(np.fft.rfft2(noise) * np.exp(-2*np.pi**2 * 4**2 * k2),
                           s=grid.shape)
    signal = (smooth - smooth.mean()) / max(smooth.std(), 1e-12)
    return OceanArcs(mean_age, 5600 * np.clip(.38 + .38 * signal, 0, 1).ravel())


def resolve_pairs(grid, old, forcing, dst, arrivals, rank, best, sweep):
    """Override the alternating tie only for physically closing ocean pairs."""
    count = len(forcing.velocity_xz)
    # A winning ocean rank excludes any continental arrival.
    pair = (arrivals == 2) & (best >= count)
    z, x = np.where(pair[dst] & (rank != best[dst]))
    tz, tx = dst[0][z, x], dst[1][z, x]
    a = old.plate_id[z, x]
    b = best[tz, tx] - count
    if int(old.step * forcing.dt) % 2:
        b = count - 1 - b
    # Only change the tie if the provisional winner is the authorized slab.
    vx,vz = forcing.velocity_xz[b].T
    bz,bx = grid.index(tx-vx,tz-vz)
    swap = np.isin((bz*grid.nx+bx)*count+a,sweep)
    best[tz[swap], tx[swap]] = rank[z[swap], x[swap]]
