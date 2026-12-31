"""Optional post-breakup thermal buoyancy, separate from rock thickness."""
from heapq import heappop, heappush

import numpy as np
from scipy.ndimage import maximum_filter, minimum_filter

from .boundaries import REPAIR

# Use the existing ocean thermal scale and broad extension donor footprint.
AMPLITUDE_M = 2600.
COOLING_TIME = 75.
RESPONSE_TIME = 6.
REACH = 27  # cells, three broad donor sigmas
MIN_HEAT = .01
HEAT_FIELDS = ("rift_heat", "margin_heat", "expressed_heat")


def rupture_contact(world, breakup):
    """Taper inland through recently stretched, connected material.

    Start on the actual newly broken floor. Visit the carrying plate's
    continental flank only, never hop across a basin or a repair streak.
    Distances are shortest 8-neighbor paths with Euclidean edge weights.
    """
    allowed = ((world.crust_type == 1) & (world.birth_source != REPAIR)
               & (world.rift_heat >= MIN_HEAT))
    nz, nx = allowed.shape
    owner = world.plate_id
    distance = np.full(allowed.shape, float(REACH))
    queue = [(0., int(z), int(x)) for z, x in zip(*np.where(breakup))]
    distance[breakup] = 0
    offsets = [(dz, dx, (dz*dz + dx*dx)**.5) for dz in (-1, 0, 1)
               for dx in (-1, 0, 1) if dz or dx]
    while queue:
        d, z, x = heappop(queue)
        if d > distance[z, x]:
            continue
        for dz, dx, length in offsets:
            zz, xx = (z+dz) % nz, (x+dx) % nx
            if (allowed[zz, xx] and owner[zz, xx] == owner[z, x]
                    and d+length < distance[zz, xx]):
                distance[zz, xx] = d+length
                heappush(queue, (d+length, zz, xx))
    return np.where(allowed, .5 + .5*np.cos(np.pi*distance/REACH), 0.)


def undisturbed(world, opening, load):
    """Does the existing five-cell support footprint lie on one plate?"""
    plate = world.plate_id
    one = maximum_filter(plate, 5, mode="wrap") == minimum_filter(plate, 5, mode="wrap")
    return (one & ~opening & (load == 0) & (world.trench_m == 0)
            & (world.arc_m == 0) & (world.belt_m == 0))


def finish_step(world, breakup, added, dt, fraction=1.):
    """Cool both fractions, dilute with shortening, confirm heat at rupture."""
    remaining = np.exp(-dt/COOLING_TIME) * (1 - added/world.thickness_m)
    for field in HEAT_FIELDS:
        getattr(world, field)[:] *= remaining
    if breakup.any():
        event = world.rift_heat * rupture_contact(world, breakup)
        # Overlapping events cannot double-count the same thermal anomaly.
        stronger = event > world.margin_heat
        world.margin_heat[stronger] = event[stronger]
        world.last_rupture[stronger] = world.step

    # Finite response to heating avoids stepping the entire margin up at
    # rupture. Once fully expressed, support decays with the cooling anomaly.
    response = -np.expm1(-dt / RESPONSE_TIME)
    world.expressed_heat[:] += response * (world.margin_heat - world.expressed_heat)
    # Reworking removes local support. The underlying thermal memory
    # continues to cool and can relax back in after renewed separation.
    world.expressed_heat[:] *= fraction
