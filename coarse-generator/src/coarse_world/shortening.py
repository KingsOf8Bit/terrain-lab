"""Optional two-layer shortening experiment. All quantities are thickness per cell."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter



@dataclass(frozen=True)
class Processes:
    underthrust: bool = False
    distributed_rift: bool = False
    evolving_supply: bool = False
    core_offset: float = 0.0
    tapered_rift: bool = False
    shortening_sigma: float = 8.0
    mobile_axis: bool = False
    variable_capacity: bool = False
    varied_shapes: bool = False

    def __post_init__(self):
        if not np.isfinite(self.core_offset):
            raise ValueError("core offset must be finite")
        if not np.isfinite(self.shortening_sigma) or self.shortening_sigma <= 0:
            raise ValueError("expected a positive shortening scale")


# Extension partitions all three fields like thickness. Repairs never clone
# the lower layer or acquire initial ancestry for their copied upper crust.
TRACKED = ("buried_m", "original_m", "buried_original_m")


def emplace(old, new, motion, merged, discarded, dst, load, capacity, compliance):
    """Partition an offer into upper thickening and advected underthrust stock.

    The losing column's two layers enter together. Reoffer part of the
    surviving lower layer as accommodation moves. Weight by available room
    but allow storage even in completely saturated regions.
    """
    released = -np.expm1(-motion.dt / 12)
    land = new.crust_type == 1
    weight = land * compliance * (.01 + (capacity/20000)**2)

    def spread(a):
        # Same order of support as the broad triangular kernel, without
        # its square footprint. The symmetric normalization preserves sum.
        return gaussian_filter(a, motion.processes.shortening_sigma, mode="wrap", truncate=3.)

    norm = spread(weight)
    target = tuple(i[merged] for i in dst)
    buried = new.buried_m
    tagged = new.buried_original_m
    offer = load + released*buried
    original = released*tagged
    np.add.at(offer, target, old.buried_m[merged])
    np.add.at(original, target, old.original_m[merged]+old.buried_original_m[merged])

    def distribute(amount):
        scaled = np.divide(amount, norm, out=np.zeros_like(norm), where=land)
        return weight * spread(scaled)

    received = distribute(offer)
    initial = distribute(original)
    # Same soft limit as structured shortening. Use one acceptance fraction
    # for both sources so a buried tag never enters the upper layer twice.
    ratio = np.divide(capacity, np.hypot(capacity,received),
                      out=np.zeros_like(norm), where=capacity>0)
    added = received*ratio
    new.original_m[:] += initial*ratio
    buried[:] = (1-released)*buried + received*(1-ratio)
    tagged[:] = (1-released)*tagged + initial*(1-ratio)
    audit = dict(lower_m=float(buried.sum()), lower_incoming_m=float(old.buried_m[merged].sum()),
                 lower_offered_m=float(offer.sum()-load.sum()-old.buried_m[merged].sum()),
                 lower_deposited_m=float((received-added).sum()),
                 lower_deleted_m=float(old.buried_m[discarded].sum()),
                 original_deleted_m=float((old.original_m[discarded]+old.buried_original_m[discarded]).sum()),
                 original_upper_m=float(new.original_m.sum()),original_lower_m=float(tagged.sum()))
    return added, audit
