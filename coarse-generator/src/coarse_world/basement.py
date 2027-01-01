"""Opt-in inheritance of differentiated continental basement."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter

from .continents import INHERITED
from .tectonics import LayeredWorld, MarginWorld, _triangular_mean, layered


@dataclass(frozen=True)
class Parameters:
    domain_sigma_m: float = 32_000.
    local_sigma_m: float = 9_000.
    shield_m: float = 950.
    basin_m: float = 320.
    regional: bool = False
    platform_m: float = -320.
    root_sigma_m: float = 16_000.


@dataclass(frozen=True, kw_only=True)
class Basement:
    # Isostatic offset at full root thickness. An intensive property of
    # exposed basement, not additional rock or a sediment reservoir.
    basement_m: np.ndarray

    def basement_support(self):
        # Do not turn young collisional thickness into a new ancient root.
        # The surviving older column thins on extension. Reworking during
        # shortening gradually suppresses expression beneath new belts.
        original = self.thickness_m - self.uplift_m/.14
        f = np.clip((original-35_000.)/4_000., 0., 1.)
        intact = f*f*(3.-2.*f)*np.exp(-self.uplift_m/2000.)
        return _triangular_mean(self.basement_m * intact, 1)

    def elevation(self, *, include_arc=True):
        return super().elevation(include_arc=include_arc) + self.basement_support()


@dataclass(frozen=True, kw_only=True)
class ContinentalWorld(Basement, LayeredWorld):
    pass


@dataclass(frozen=True, kw_only=True)
class ContinentalMarginWorld(Basement, MarginWorld):
    pass


class Regional:
    def basement_support(self):
        # An exposed root loses expression with accumulated log stretch.
        intact = np.exp(-4.*self.extension - self.uplift_m/2000.)
        return _triangular_mean(self.basement_m * intact, 1)


class RegionalWorld(Regional, ContinentalWorld):
    pass


class RegionalMarginWorld(Regional, ContinentalMarginWorld):
    pass


def initialize(grid, world, seed, p=Parameters()):
    """Sample the buoyancy contrasts once, before any plate motion."""
    if world.step:
        raise ValueError("basement requires the original crust")
    rng = np.random.default_rng([seed, 21])

    def fabric(sigma):
        field = gaussian_filter(rng.standard_normal(grid.shape), sigma/grid.cell_blocks, mode="wrap")
        return (field-field.mean())/max(field.std(), 1e-10)

    # Broad domains with internally varied margins. Inherited deformation
    # weakens positive roots, favouring intervening low platforms.
    broad, local = fabric(p.domain_sigma_m), fabric(p.local_sigma_m)
    margins = isinstance(world, MarginWorld)
    if p.regional:
        # Let the regional thickness of the old basement govern how
        # completely a coherent root developed before the simulation.
        fraction = np.clip((world.thickness_m-35_000.)/4000., 0., 1.)*world.crust_type
        root = gaussian_filter(fraction, p.root_sigma_m/grid.cell_blocks, mode="wrap")
        belts = gaussian_filter((world.seed_province==INHERITED).astype(float),
                                p.local_sigma_m/grid.cell_blocks, mode="wrap")
        contrast = .5+.5*np.tanh(broad-.6*belts+.16*local)
        offset = root*((p.shield_m-p.platform_m)*contrast+p.platform_m)
        if p.platform_m>0:
            # A depleted root requires intact continental basement, even
            # where a regional average extends underneath thin margins.
            offset *= np.clip((world.thickness_m-33_000.)/4000., 0., 1.)
        kind = RegionalMarginWorld if margins else RegionalWorld
        return kind(**vars(layered(world)), basement_m=offset*world.crust_type)

    contrast = broad + .32*local
    contrast -= .55*(world.seed_province == INHERITED)
    buoyancy = np.tanh(1.35*contrast)
    offset = np.where(buoyancy>0, p.shield_m, p.basin_m)*buoyancy
    kind = ContinentalMarginWorld if margins else ContinentalWorld
    return kind(**vars(layered(world)), basement_m=offset*world.crust_type)
