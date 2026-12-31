"""Post-run plan-view clearance and wide basins behind narrower gateways."""
from heapq import heappop, heappush

import numpy as np
from scipy import ndimage

from .connectivity import wrapped_labels


def distance_to_land(land):
    """Exact periodic Euclidean distance to the nearest land cell centre."""
    nz, nx = land.shape
    if not land.any():
        return np.full(land.shape, np.inf)
    return ndimage.distance_transform_edt(np.tile(~land, (3, 3)))[nz:2*nz, nx:2*nx].copy()


def widest_routes(clearance, source):
    """Maximum bottleneck clearance along four-connected routes to source.

    In a max-priority flood the first visit from a settled cell is optimal.
    The limiting cell is propagated along the winning path.
    """
    nz, nx = clearance.shape
    width = np.zeros(clearance.size)
    throat = np.full(clearance.size, -1)
    distance = clearance.ravel()
    queue = []
    for i in np.flatnonzero(source).tolist():
        width[i] = distance[i]
        throat[i] = i
        heappush(queue, (-distance[i], i))
    while queue:
        neg, i = heappop(queue)
        z, x = divmod(i, nx)
        for j in (z*nx+(x-1)%nx, z*nx+(x+1)%nx, (i-nx)%distance.size, (i+nx)%distance.size):
            if throat[j] >= 0 or not distance[j]:
                continue
            width[j] = min(-neg, distance[j])
            throat[j] = j if distance[j] <= -neg else throat[i]
            heappush(queue, (-width[j], j))
    return width.reshape(clearance.shape), throat.reshape(clearance.shape)


def water_metrics(land):
    """Use the broadest part of the largest water component as the reference."""
    distance = distance_to_land(land)
    if land.all() or not land.any():
        return dict(basins=[], closed_cells=0), distance, np.zeros_like(distance)
    labels = wrapped_labels(~land, diagonal=False)
    main = labels == (np.bincount(labels.ravel())[1:].argmax() + 1)
    source = main & (distance >= .8 * distance[main].max())
    escape, throat = widest_routes(distance, source)
    pools = wrapped_labels(main & (distance > escape), diagonal=False)
    candidates = []
    if pools.max():
        peaks = ndimage.maximum_position(distance, pools, np.arange(1, pools.max()+1))
        for z, x in peaks:
            radius, limit = distance[z, x], escape[z, x]
            # Disk diameters measured between opposite cell edges. A
            # one-cell channel with centre clearance one has width one.
            diameter, gateway = 2*radius-1, 2*limit-1
            if diameter >= 11 and gateway <= .65 * diameter:
                gz, gx = divmod(int(throat[z, x]), land.shape[1])
                candidates.append(dict(x=int(x), z=int(z), basin_width=float(diameter),
                                       gateway_x=gx, gateway_z=gz, gateway_width=float(gateway)))
    candidates.sort(key=lambda c: -c["basin_width"])
    median, p90, maximum = np.percentile(distance[~land], [50, 90, 100])
    return dict(median=float(median), p90=float(p90), maximum=float(maximum),
                closed_cells=int((~land & ~main).sum()), basins=candidates), distance, escape


def marine_mask(elevation, datum):
    """Largest four-connected water component, with no reference to the cuts."""
    labels = wrapped_labels(elevation <= datum, diagonal=False)
    sizes = np.bincount(labels.ravel())
    if len(sizes) == 1:
        return np.zeros_like(labels, bool)
    ids = np.flatnonzero(sizes[1:] == sizes[1:].max()) + 1
    if len(ids) > 1:
        depth = ndimage.minimum(elevation, labels, ids)
        ids = ids[np.argmin(depth):][:1]
    return labels == ids[0]


def ocean_draw(seed, triangle=(.60, .70, .80)):
    if len(triangle) != 3:
        raise ValueError("supply minimum, mode and maximum")
    a, b, c = triangle
    if not 0 < a <= b <= c < 1 or a == c:
        raise ValueError("expected 0 < min <= mode <= max < 1 and min < max")
    return float(np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(9,))).triangular(a,b,c))


def calibrate(elevation, target):
    """Closest attainable initial marine area. Account for sudden basin joins."""
    if not 0 < target < 1:
        raise ValueError("target must be between zero and one")
    levels = np.unique(elevation)
    lo, hi = -1, len(levels)-1
    below, above = 0., 1.
    while hi-lo > 1:
        mid = (lo+hi)//2
        fraction = marine_mask(elevation, levels[mid]).mean()
        if fraction < target:
            lo, below = mid, fraction
        else:
            hi, above = mid, fraction
    if target-below < above-target:
        return float(levels[lo] if lo>=0 else np.nextafter(float(levels[0]), -np.inf))
    return float(levels[hi])
