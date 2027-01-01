"""Volume-conserving resampling of continental material in an opening."""

from dataclasses import replace

import numpy as np
from scipy.ndimage import gaussian_filter

from .boundaries import REPAIR
from .margins import HEAT_FIELDS
from .shortening import TRACKED

BREAK_STRAIN = np.log(2.0)
BREAK_THICKNESS_M = 20_000


def _box(field, radius=3):
    """Sum a symmetric box (7 by 7 at reference pitch) including both wrapped joins."""
    for axis in (0, 1):
        field = sum(np.roll(field, offset, axis) for offset in range(-radius, radius+1))
    return field


def fill_openings(grid, old, new, forcing, gap):
    """Split old continental columns before transport, even if they later merge.

    Each opening requests one cell of area, shared by nearby continental
    columns. A column serving demand D stretches to 1+D times its area. Keep
    one cell at reduced thickness and put the rest into the requested cells.
    """
    land = old.crust_type == 1
    opening = gap & land & forcing.extension
    breakup = (opening & (old.extension >= BREAK_STRAIN) &
               (old.thickness_m <= BREAK_THICKNESS_M))
    split = opening & ~breakup
    ocean = gap & ~split
    ids = new.step * gap.size + forcing.site_id
    new.spread(ocean, old.plate_id[ocean], ids[ocean])
    if forcing.processes.mobile_axis:
        assign_floor(grid, old, new, forcing, ocean & ~breakup)
    z, x = np.where(ocean)
    new.crust_type[ocean] = 0
    scale = forcing.sampling_scale
    elapsed = int(new.step * forcing.dt * scale)
    if forcing.processes.evolving_supply:
        # Evaluate the supply at this site. Avoid locking the noise phase
        # to a plate translating by exactly (+1,-1) cells per time unit.
        phase = new.step * forcing.dt / 24
        first = np.arctanh((forcing.ridge_thickness_m[ocean]-7000)/1100)
        second = forcing.ridge_quadrature[forcing.site_id[ocean]]
        signal = np.cos(phase)*first + np.sin(phase)*second
        new.thickness_m[ocean] = 7000 + 1100*np.tanh(signal)
    else:
        new.thickness_m[ocean] = forcing.ridge_thickness_m[grid.index(x-elapsed, z+elapsed)]
    new.uplift_m[ocean] = 0
    new.seed_province[ocean] = 0
    new.deformation_age[ocean] = -1
    new.extension[ocean] = 0
    if not split.any():
        return old, split, breakup

    # Every request includes at least its own prior continental column.
    def tapered(a):
        # A seven-sample box has variance four along each axis.
        return gaussian_filter(a, 2.*scale, mode="wrap", truncate=3.)

    def broad(a):
        return gaussian_filter(a, 9.*scale, mode="wrap", truncate=3.)

    # Diffuse strain only until localization. Compute all demands against
    # the same donor pool, including where the two footprints overlap.
    def local(a):
        if forcing.processes.tapered_rift:
            return tapered(a)
        return _box(a, round(3*scale))

    young = split & (old.extension < .18) & forcing.processes.distributed_rift
    groups = []
    demand = np.zeros_like(old.thickness_m)
    for mask, kernel in ((split & ~young, local), (young, broad)):
        if mask.any():
            support = kernel(land.astype(float))
            request = np.divide(mask, support, out=np.zeros_like(support), where=mask)
            demand += kernel(request) * land
            groups.append((mask, kernel, support))
    stretch = 1 + demand
    tracked = TRACKED if forcing.processes.underthrust else ()
    donors = replace(old, thickness_m=old.thickness_m / stretch,
                     uplift_m=old.uplift_m / stretch,
                     extension=old.extension + np.log1p(demand),
                     **{k:getattr(old,k)/stretch for k in tracked})

    if hasattr(old, "rift_heat"):
        # Old area carries its cooled fraction. New area exposes hot mantle.
        # Use the same donor weights for stretched samples as for thickness.
        eligible = old.birth_source != REPAIR
        donors = replace(donors, rift_heat=(old.rift_heat + demand*eligible)/stretch,
                         margin_heat=old.margin_heat/stretch, expressed_heat=old.expressed_heat/stretch)
        tracked += HEAT_FIELDS

    if hasattr(old, "basement_m"):
        # Average exposed composition like strain, never add it to mass.
        tracked += ("basement_m",)

    # New sample IDs represent stretched existing rock. Its age and material
    # label come from the previous local parcel, not a new ridge birth.
    new.plate_id[split] = old.plate_id[split]
    new.crust_id[split] = ids[split]
    new.crust_type[split] = 1
    new.age_steps[split] = old.age_steps[split] + forcing.dt
    new.seed_province[split] = old.seed_province[split]
    age = old.deformation_age[split]
    new.deformation_age[split] = age + (age >= 0) * forcing.dt
    for key in ("thickness_m", "uplift_m", "extension", *tracked):
        for mask, kernel, support in groups:
            total = kernel(getattr(donors, key) * land)
            getattr(new, key)[mask] = total[mask] / support[mask]
    return donors, split, breakup


def assign_floor(grid, old, new, forcing, mask):
    """Experimental ridge position from the two trailing plate margins.

    In a one-sided opening, keeping the old owner in every vacancy pins
    the axis to that side. Allocate ocean births by local support in the
    translated plate masks. Restrict candidates to the actual opening pair.
    """
    z, x = np.where(mask)
    v = forcing.velocity_xz
    a = old.plate_id[z, x]
    vx, vz = v[a].T
    b = old.plate_id[grid.index(x-vx, z-vz)]
    dz, dx = np.mgrid[-5:6, -5:6].reshape(2, -1)
    weights = np.exp(-(dx**2 + dz**2) / 8)

    def support(p):
        vx, vz = v[p].T
        sites = grid.index((x-vx)[:, None]+dx, (z-vz)[:, None]+dz)
        return ((old.plate_id[sites] == p[:, None]) * weights).sum(axis=1)

    delta = support(a) - support(b)
    choose_a = np.where(abs(delta) < 1e-10, new.step % 2 == 0, delta > 0)
    new.plate_id[z, x] = np.where(choose_a, a, b)
