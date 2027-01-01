"""Native lengths unless explicitly reduced. All operators are periodic."""
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from coarse_world.connectivity import wrapped_labels
from coarse_world.drainage import connected
from coarse_world.water import distance_to_land


def straight(depth):
    # Count strict transverse peaks on four axes, excluding shallow tails.
    longest = []
    lines = np.zeros_like(depth, bool)
    for dz, dx in ((1,0),(0,1),(1,1),(1,-1)):
        peak = (depth > 1000) & (depth > np.roll(depth, (dx,-dz), (0,1))) & (
            depth > np.roll(depth, (-dx,dz), (0,1)))
        run = peak
        n = 0
        while run.any() and n < max(depth.shape):
            n += 1
            if n == 10:
                for i in range(10):
                    lines |= np.roll(run, (-i*dz,-i*dx), (0,1))
            run = peak & np.roll(run, (dz,dx), (0,1))
        longest.append(n)
    return dict(axis=max(longest[:2]), diagonal=max(longest[2:]), long_cells=lines.sum())


def shelves(h, sea):
    band = sea & (h >= -200)
    relief = ndimage.maximum_filter(h, 5, mode="wrap")-ndimage.minimum_filter(h, 5, mode="wrap")
    broad = (relief <= 100) & (ndimage.minimum_filter(band, 5, mode="wrap") > 0)
    width = 2*distance_to_land(~band)-1
    return dict(shallow=band.sum(), gentle=(band & (relief<=100)).sum(), platform=broad.sum(),
                width=width[band].max(initial=0)), broad


def components(d):
    h, sea, v = d["h"], d["marine"], d["volcanic_m"]
    labels = wrapped_labels(h > 0)
    area = np.bincount(labels.ravel())
    continental = np.bincount(labels.ravel(), d["crust_type"].ravel(), len(area))
    raised = (h>0) & (h<=v)
    old = raised & (v >= 1000) & (d["last_arc_step"]<=d["t"]-12)
    shore = np.logical_or.reduce([np.roll(sea,i,j) for i in (-1,1) for j in (0,1)])
    sites = []
    for k in np.unique(labels[shore & (labels>0)]):
        if continental[k] and not 64 <= area[k] <= 2048:
            continue
        mask = labels == k
        if not continental[k] and not (mask & raised).any():
            continue
        z,x = np.unravel_index(np.where(mask,h,-np.inf).argmax(), h.shape)
        sites.append(dict(id=k, z=z, x=x, area=area[k], high=h[z,x], old=(old & mask).sum(),
                          kind="continental" if continental[k] else "volcanic"))
    # Include medium fragments and volcanic islands of at least four cells.
    # Keep the smaller peaks for the individual remnant screens.
    members = [p for p in sites if p["area"]>=4]
    points = [np.argwhere(shore & (labels==p["id"])) for p in members]
    gaps = np.full((len(members),len(members)), np.inf)
    for i, a in enumerate(points):
        tree = cKDTree(a, boxsize=h.shape)
        for j in range(i):
            gaps[i,j] = gaps[j,i] = tree.query(points[j])[0].min()
    groups = []
    todo = set(range(len(members)))
    while todo:
        group = {min(todo)}
        while True:
            near = set(np.where(gaps[list(group)]<=24)[1])-group
            if not near:
                break
            group |= near
        todo -= group
        if len(group)>=3:
            row = [members[i] for i in sorted(group)]
            groups.append((row, gaps[list(group)].min(axis=1).mean()))
    volcanic = [r for r in sites if r["kind"]=="volcanic"]
    sizes = [r["area"] for r in volcanic]
    highs = sea & (v>=1000) & (h>=-500) & (d["crust_type"]==0)
    stats = dict(volcanoes=len(sizes), volcanic_dry=sum(sizes), biggest=max(sizes, default=0),
                 medium=sum(n>=16 for n in sizes), banks=highs.sum(), fragments=len(sites)-len(sizes),
                 groups=len(groups), grouped=sum(len(a) for a,_ in groups))
    return stats, labels, sites, groups


def reduce4(a, z, x):
    nz,nx = a.shape
    return np.roll(a, (z,x), (0,1)).reshape(nz//4,4,nx//4,4).mean((1,3))


def phases(d, labels):
    # For each native component, track which reduced dry bodies touch
    # any block containing its cells. A merger counts as one body.
    for z in range(4):
        for x in range(4):
            h = reduce4(d["h"],z,x)
            sea = connected(h, 0., reduce4(d["seeds"],z,x)>0)
            reduced = wrapped_labels(h>0)
            cover = np.roll(reduced.repeat(4,0).repeat(4,1),(-z,-x),(0,1))
            hit = (labels>0)&(cover>0)
            n = reduced.max()+1
            pairs = np.unique(labels[hit]*n+cover[hit])
            links = {}
            for k in pairs:
                links.setdefault(k//n,set()).add(k%n)
            yield z,x,h,sea,links
