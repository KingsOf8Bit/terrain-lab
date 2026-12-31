"""Numerical review metrics for periodic worlds. No changes to simulation state."""

import numpy as np


def land_metrics(land):
    """Eight-connected components, tracked in unwrapped cell coordinates."""
    nz, nx = land.shape
    remaining = set(np.flatnonzero(land).tolist())
    total = len(remaining)
    components = []
    offsets = [(dz, dx) for dz in (-1, 0, 1) for dx in (-1, 0, 1) if dz or dx]
    while remaining:
        start = remaining.pop()
        positions = {start: divmod(start, nx)}
        stack = [positions[start]]
        loop_x = loop_z = False
        while stack:
            z, x = stack.pop()
            for dz, dx in offsets:
                zz, xx = z + dz, x + dx
                key = (zz % nz) * nx + xx % nx
                if key in remaining:
                    remaining.remove(key)
                    positions[key] = (zz, xx)
                    stack.append((zz, xx))
                elif key in positions:
                    # Two paths to a cell differing by a period form a loop.
                    rz, rx = positions[key]
                    loop_z |= rz != zz
                    loop_x |= rx != xx
        components.append(dict(cells=len(positions), loop_x=loop_x, loop_z=loop_z))
    components.sort(key=lambda c: (-c["cells"], c["loop_x"], c["loop_z"]))
    return dict(land_cells=total, land_fraction=total / land.size,
                largest_share=components[0]["cells"] / total if total else 0,
                components=components)


def narrow_cells(mask):
    """Cells with no like neighbor on either side along at least one axis."""
    return mask & ~((np.roll(mask, 1, 0) | np.roll(mask, -1, 0)) &
                    (np.roll(mask, 1, 1) | np.roll(mask, -1, 1)))


def audit(data, sea_level, step, velocity, paths=None):
    h = data["elevation_m"]
    land = land_metrics(h > sea_level)
    new = data["new_ocean"]
    thin = narrow_cells(new)
    plates = data["plate_id"]
    boundary = np.logical_or.reduce([plates != np.roll(plates, d, axis)
                                     for axis in (0, 1) for d in (-1, 1)])
    cap = data["thickness_m"] >= 65_000
    # Decode the birth time and origin from each gap parcel's ID, then
    # independently predict its current position using the plate velocity.
    birth_step, site = divmod(data["crust_id"], h.size)
    age = step - birth_step
    z, x = np.indices(h.shape)
    nz, nx = h.shape
    shift = (velocity[plates] * age[..., None] if paths is None else
             paths[step, plates] - paths[birth_step, plates])
    dx, dz = np.moveaxis(shift, -1, 0)
    misplaced = ((site % nx + dx) % nx != x) | ((site // nx + dz) % nz != z)
    mismatch = (age != data["age_steps"]) | (data["crust_type"] != 0) | misplaced
    neighbors = [np.roll(h, d, axis) for axis in (0, 1) for d in (-1, 1)]
    relief = np.maximum.reduce([h, *neighbors]) - np.minimum.reduce([h, *neighbors])
    return dict(**land, capped_cells=int(cap.sum()), flat_4620=int(np.isclose(
        h, 4620, atol=1e-8, rtol=0).sum()), max_m=float(h.max()),
        high_cells=int((h >= 3000).sum()),
        low_relief_high_cells=int(((h >= 3000) & (relief < 10)).sum()),
        new_floor_transport_errors=int((new & mismatch).sum()),
        transport_errors=int(misplaced.sum()),
        min_m=float(h.min()), new_floor=int(new.sum()), narrow_new_floor=int(thin.sum()),
        narrow_at_boundary=int((thin & boundary).sum()),
        narrow_age_zero=int((thin & (data["age_steps"] == 0)).sum()))
