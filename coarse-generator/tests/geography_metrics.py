"""M18 screens. Lengths and areas in original cell units at both resolutions."""
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from coarse_world.connectivity import wrapped_labels
from coarse_world.drainage import connected
from coarse_world.water import distance_to_land, widest_routes


def reduce_period(a, scale):
    """Cell means centred at native grid intersections, straddling both cuts."""
    nz, nx = a.shape
    if nz % scale or nx % scale:
        raise ValueError("expected whole periodic blocks")
    return np.roll(a, (scale//2, scale//2), (0, 1)).reshape(
        nz//scale, scale, nx//scale, scale).mean(axis=(1, 3))


def islands(dry, sea, scale):
    """Medium islands grouped by shortest marine shoreline separation."""
    labels = wrapped_labels(dry)
    size = np.bincount(labels.ravel())*scale**2
    shore = dry & np.logical_or.reduce([np.roll(sea, i, j) for i in (-1, 1) for j in (0, 1)])
    ids = [i for i in np.unique(labels[shore]) if 64 <= size[i] <= 2048]
    sites = [np.argwhere((labels == i) & shore) for i in ids]
    distances = np.full((len(ids), len(ids)), np.inf)
    for i, points in enumerate(sites):
        tree = cKDTree(points, boxsize=dry.shape)
        for j in range(i):
            distances[i, j] = distances[j, i] = tree.query(sites[j])[0].min()*scale
    # Connected components of the island proximity graph, including chains.
    groups = []
    remaining = set(range(len(ids)))
    while remaining:
        group = {min(remaining)}
        pending = list(group)
        while pending:
            j = pending.pop()
            extra = set(np.flatnonzero(distances[j] <= 24))-group
            group |= extra
            pending.extend(extra)
        remaining -= group
        if len(group) >= 3:
            members = [ids[i] for i in sorted(group)]
            anchor = sites[max(sorted(group), key=lambda i: size[ids[i]])][0]
            groups.append((dict(z=anchor[0]*scale, x=anchor[1]*scale, members=len(group),
                                area=size[members].sum(), gap=distances[list(group)].min(axis=1).mean()),
                           np.isin(labels, members)))
    groups.sort(key=lambda r: (r[0]["members"], r[0]["area"]), reverse=True)
    ranks = sorted(size[1:].tolist(), reverse=True)
    return dict(ranks=" ".join(map(str, ranks)), largest=max(ranks, default=0)/max(sum(ranks), 1),
                islands=len(ids), groups=len(groups), grouped=sum(row["members"] for row, _ in groups),
                nearest=np.median(distances.min(axis=1)) if len(ids) > 1 else None), groups


def extensions(dry, scale):
    """Long dry projections from broad interiors. Includes connecting isthmuses."""
    clearance = np.maximum(0., (distance_to_land(~dry)-.5)*scale)
    core = clearance >= 12
    deep = (clearance >= 24).sum()*scale**2
    if not core.any():
        return deep, []
    reach = distance_to_land(core)*scale
    width, throat = widest_routes(clearance, core)
    lobes = wrapped_labels((reach > 12) & (width > 0), diagonal=False)
    results = []
    for k in range(1, lobes.max()+1):
        mask = lobes == k
        area = mask.sum()*scale**2
        if area < 128 or reach[mask].max() < 36:
            continue
        # Broadest section in the distal part, avoiding the last shoreline pixel.
        head = np.where(mask & (reach >= 32), clearance, 0).argmax()
        z, x = divmod(head, dry.shape[1])
        gz, gx = divmod(throat.flat[head], dry.shape[1])
        results.append((dict(z=z*scale, x=x*scale, area=area, reach=reach[mask].max()-12,
                             neck=2*width.flat[head], neck_z=gz*scale, neck_x=gx*scale), mask))
    return deep, sorted(results, key=lambda r: r[0]["reach"], reverse=True)


def gateways(height, sea, scale):
    """Independent best widths and depths to the same broad open ocean."""
    clearance = np.maximum(0., (distance_to_land(~sea)-.5)*scale)
    source = sea & (clearance >= .8*clearance.max())
    width, throat = widest_routes(clearance, source)
    depth, _ = widest_routes(np.where(sea, -height+1, 0.), source)
    depth = np.maximum(0, depth-1)
    pools = wrapped_labels(sea & (clearance > width), diagonal=False)
    peaks = ndimage.maximum_position(clearance, pools, np.arange(1, pools.max()+1)) if pools.max() else []
    results = []
    for z, x in peaks:
        radius = clearance[z, x]
        if 2*radius < 20 or width[z, x] > .6*radius:
            continue
        gz, gx = divmod(throat[z, x], sea.shape[1])
        results.append((dict(z=z*scale, x=x*scale, diameter=2*radius, width=2*width[z, x],
                             depth=depth[z, x], gate_z=gz*scale, gate_x=gx*scale),
                        pools == pools[z, x]))
    return sorted(results, key=lambda r: r[0]["diameter"], reverse=True), 2*width, depth


def measure(height, ocean_site, scale):
    h = reduce_period(height, scale)
    sites = reduce_period(ocean_site, scale) > 0
    sea = connected(h, 0., sites)
    if not sea.any():
        raise ValueError("designated marine site no longer submerged")
    dry = h > 0
    summary, chains = islands(dry, sea, scale)
    deep, tips = extensions(dry, scale)
    basins, width, depth = gateways(h, sea, scale)
    summary.update(dry=dry.mean(), marine=sea.mean(), interior=deep,
                   shallow=(sea & (h >= -200)).sum()*scale**2,
                   extensions=len(tips), extended=sum(row["area"] for row, _ in tips),
                   basins=len(basins), longest=tips[0][0]["reach"] if tips else 0.)
    return summary, dict(chains=chains, tips=tips, basins=basins), (h, sea, width, depth)
