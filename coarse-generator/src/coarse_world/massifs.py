"""Experimental local partition of the support from continental shortening."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter


@dataclass(frozen=True)
class Parameters:
    fabric_sigma_m: float = 7200.
    exchange_sigma_m: float = 20000.
    amplitude_m: float = 950.
    toe_m: float = 600.
    strength: float = 1.


class Massifs:
    def __init__(self, grid, seed, parameters=Parameters()):
        if not 0 <= parameters.strength <= 1:
            raise ValueError("massif strength must be in [0, 1]")
        self.p = parameters
        self.pitch = grid.cell_blocks
        # Independent material heterogeneity. Site of birth stays encoded
        # in the parcel ID even across the cuts and after plate splits.
        rng = np.random.default_rng([seed, 17])
        field = gaussian_filter(rng.standard_normal(grid.shape),
                                self.p.fabric_sigma_m/self.pitch, mode="wrap")
        self.fabric = np.tanh((field-field.mean())/max(field.std(), 1e-12)).ravel()

    def relief(self, state, base, datum):
        """Transfer support between nearby columns, leaving rock budgets alone."""
        p = self.p
        # Both donors and recipients must already carry shortened high ground.
        # |F_i-F_j| <= 2, so even maximal transfer cannot strip more than
        # the recorded uplift or lower a column through the toe.
        available = np.minimum(state.uplift_m, base-datum-p.toe_m)
        w = state.crust_type * np.clip(available/(2*p.amplitude_m), 0, 1)
        f = self.fabric[state.crust_id % base.size]
        # Blend neighbouring blocks at contacts over one cell.
        f = gaussian_filter(f, 1., mode="wrap")

        def regional(a):
            return gaussian_filter(a, p.exchange_sigma_m/self.pitch, mode="wrap")

        # G_ij w_i w_j (F_i - F_j) is antisymmetric for a wrapped Gaussian.
        return p.strength*p.amplitude_m*w*(f*regional(w) - regional(w*f))
