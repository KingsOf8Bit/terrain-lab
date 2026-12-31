"""Seeded continental assemblies and inherited material, independent of plates."""

import numpy as np

from .surface import periodic_noise


OCEAN, MARGIN, CORE, INHERITED, ACTIVE = range(5)
PROVINCES = ["Oceanic", "Continental", "Stable core", "Seeded belt", "Active collision"]


def assemblies(grid, seed, count, fragments, *, hierarchy=False, clustered=False, wider=False, varied=False,
               blocks=False, labels=None):
    """Combine unequal, multi-lobed regions on a warped periodic domain."""
    placement, warp_x, warp_z, margins = seed.spawn(4)
    sites = []
    rng = np.random.default_rng(placement)
    scale = np.sqrt(grid.nx * grid.nz / count)
    z, x = np.indices(grid.shape)
    x = x + .055 * scale * np.tanh(periodic_noise(grid, warp_x, 420_000))
    z = z + .055 * scale * np.tanh(periodic_noise(grid, warp_z, 420_000))
    score = np.full(grid.shape, -np.inf)
    clearance = np.full(grid.shape, np.inf)
    for i in range(count + fragments):
        small = i >= count
        radius = scale * (rng.uniform(.065, .14) if small else
                          .43 - .19 * i / max(count - 1, 1))
        if hierarchy and not small:
            base, span = (.135, .46) if wider else (.18, .35)
            radius = scale * (base + span * (1 - i / max(count - 1, 1))**1.65)
        # Place large assemblies first. Sample fragments in the remaining ocean.
        if i == 0:
            choices = np.arange(score.size)
        else:
            threshold = min(.85 * clearance.max(), radius + .10 * scale)
            choices = np.flatnonzero(clearance >= threshold)
            if clustered and small:
                # Placement experiment only. Sample near existing regions
                # (including earlier fragments) without specifying locations.
                near = np.flatnonzero((clearance >= .5 * radius) &
                                      (clearance <= radius + .10 * scale))
                if near.size:
                    choices = near
        row, col = divmod(rng.choice(choices), grid.nx)
        dx, dz = grid.displacement(x - x[row, col], z - z[row, col])
        clearance = np.minimum(clearance, np.hypot(dx, dz) - radius)
        angle = rng.uniform(0, np.pi)
        if blocks:
            sites.append((x[row, col], z[row, col], radius, angle, small))
        u = (dx * np.cos(angle) + dz * np.sin(angle)) / radius
        v = (dz * np.cos(angle) - dx * np.sin(angle)) / radius
        if varied:
            # Area-preserving anisotropy and a bend in local assembly coordinates.
            # Reuse the same sites, wing placements and background fields.
            ratio = 1 + .65 * np.sin(2 * angle)**2
            u, v = u / ratio, v * ratio
            v = v + .32 * np.sin(3*u + 2*angle)
        distance = np.hypot(u / 1.06, v / rng.uniform(.58, .82))
        if not small:
            for _ in range(4):
                a = rng.uniform(0, 2 * np.pi)
                wing = np.hypot(u - .75 * np.cos(a), v - .65 * np.sin(a))
                distance = np.minimum(distance, wing / rng.uniform(.36, .60))
        score = np.maximum(score, 1 - distance)
    background = periodic_noise(grid, margins, 250_000)
    reference = .15 + 2.45 * (score + .13 * background)
    if blocks:
        from .origins import accrete
        return accrete(grid, seed.spawn(1)[0], sites, x, z, background, reference, labels)
    return reference


def inheritance(grid, seed, core, continental):
    """Pre-simulation deformation follows curved contours through continents."""
    fabric, history = seed.spawn(2)
    structure = periodic_noise(grid, fabric, 850_000)
    belt = continental & (np.abs(structure) < .20)
    seeded = np.where(continental, MARGIN, OCEAN).astype(np.uint8)
    seeded[continental & (core > 1.1)] = CORE
    seeded[belt] = INHERITED
    past = np.rint(100 + 55 * np.tanh(periodic_noise(grid, history, 450_000)))
    age = np.where(belt, past, -1).astype(np.int32)
    return seeded, age
