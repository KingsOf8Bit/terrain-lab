"""Wrapped D8 with equilibrium lakes and explicit spill edges.

Indices are flat C-order cell numbers. Self receivers are terminals. Runoff
is measured in equivalents of one cell's mean supply per unit time.
"""
import argparse
from collections import defaultdict, deque
from dataclasses import dataclass
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from .connectivity import wrapped_labels
from .water import marine_mask

# Prefer cardinal links, then a fixed compass order, never clipped neighbors.
D8 = ((0, 1), (1, 0), (0, -1), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1))
LOSS = 6.


def _reference(h, seeds):
    """Anchor index ties to the input, even with several equal marine sites."""
    if seeds.sum() == 1:
        return int(seeds.argmax())
    if np.count_nonzero(h == h.min()) == 1:
        return int(h.argmin())
    if np.count_nonzero(h == h.max()) == 1:
        return int(h.argmax())
    # Only needed for tied extrema. Rank periodic words by doubling their
    # length, first within each row then across rows. Equal final ranks
    # imply an exact translational symmetry of both inputs.
    rank = 2*np.unique(h, return_inverse=True)[1] + seeds
    for axis in (1, 0):
        span = 1
        while span < h.shape[axis]:
            pair = rank*(int(rank.max())+1) + np.roll(rank, -span, axis)
            rank = np.unique(pair, return_inverse=True)[1]
            if np.count_nonzero(rank == 0) == 1:
                return int(rank.argmin())
            span *= 2
    return int(rank.argmin())


def ocean_seed(base, datum):
    """Designate a deep site in the main tectonic sea before surface offsets."""
    main = marine_mask(base, datum)
    seed = np.zeros_like(main)
    if main.any():
        candidates = main & (base == base[main].min())
        index = candidates.argmax()
        if candidates.sum() > 1:
            origin = divmod(_reference(base, candidates), base.shape[1])
            ids = np.arange(base.size).reshape(base.shape)
            rank = np.roll(ids, origin, axis=(0, 1))
            index = np.where(candidates, rank, base.size).argmin()
        seed.flat[index] = True
    return seed


def connected(height, datum, seeds):
    labels = wrapped_labels(height <= datum, diagonal=False)
    wet = np.zeros(labels.max()+1, bool)
    wet[labels[seeds]] = True
    wet[0] = False
    return wet[labels]


def _links(h, datum):
    """Yield neighbors and allowed links. No diagonal seawater leaks."""
    ids = np.arange(h.size, dtype=np.int32).reshape(h.shape)
    for dz, dx in D8:
        j = np.roll(ids, (-dz, -dx), (0, 1))
        # Four-connected water convention below datum, D8 on exposed rock.
        allowed = True if not dz*dx else (h > datum) | (h.ravel()[j] > datum)
        yield j, allowed, np.hypot(dx, dz)


def _downhill(h, sea, datum, rank):
    r = np.arange(h.size, dtype=np.int32).reshape(h.shape)
    slope = np.zeros_like(h)
    for j, allowed, length in _links(h, datum):
        drop = (h-h.ravel()[j])/length
        take = allowed & (drop > slope) & ~sea
        np.copyto(r, j, where=take)
        np.copyto(slope, drop, where=take)

    # Propagate across level ground from exits in simultaneous rings.
    # The remaining level components are genuine pits. Collapse each to
    # one representative, including an entirely flat, oceanless torus.
    pending = (slope == 0) & ~sea
    nz, nx = h.shape
    while pending.any():
        found = np.zeros_like(pending)
        for j, allowed, _ in _links(h, datum):
            take = pending & ~found & allowed & ~pending.ravel()[j] & (h == h.ravel()[j])
            np.copyto(r, j, where=take)
            found |= take
        if not found.any():
            break
        pending &= ~found
    pits = np.flatnonzero(pending)
    for i in pits[np.argsort(rank[pits])]:
        if not pending.flat[i]:
            continue
        pending.flat[i] = False
        queue = deque([int(i)])
        while queue:
            k = queue.popleft()
            z, x = divmod(k, nx)
            for dz, dx in D8:
                j = (z+dz) % nz * nx + (x+dx) % nx
                if pending.flat[j] and h.flat[k] == h.flat[j] and (not dz*dx or h.flat[k] > datum):
                    pending.flat[j] = False
                    r.flat[j] = k
                    queue.append(j)
    return r.ravel()


def _roots(r):
    a = r
    for _ in range(r.size.bit_length()+1):
        b = a[a]
        if np.array_equal(b, a):
            return a
        a = b
    raise RuntimeError("receiver cycle")


def _saddles(h, datum, pits, rank):
    """Sorted divide links between pit catchments. All marine drains are -1."""
    edges = []
    for j, allowed, length in _links(h, datum):
        j = j.ravel()
        i = np.flatnonzero((pits != pits[j]) & np.ravel(allowed))
        edges.append((i, j[i], np.full(i.size, length)))
    i, j, lengths = (np.concatenate(a) for a in zip(*edges))
    level = np.maximum(h.ravel()[i], h.ravel()[j])
    # Symmetric total ordering makes every directed cycle a mutual pair.
    order = np.lexsort((np.maximum(rank[i], rank[j]), np.minimum(rank[i], rank[j]),
                        np.minimum(h.ravel()[i], h.ravel()[j]), lengths, level))
    return i[order], j[order], level[order]


@dataclass
class Pool:
    heights: np.ndarray
    edge: tuple | None = None
    incoming: int = 0
    supply: float = 0.
    cost: float = 0.
    release: float = 0.


def _balance(pools, owner, edges, loss):
    """Solve downstream chains, then test mutual minima for coalescence."""
    for p in pools.values():
        p.edge = None
        p.incoming = 0
        p.supply = float(p.heights.size)
        p.cost = np.inf
        p.release = 0.
    i, j, level = edges
    a, b = owner[i], owner[j]
    valid = np.flatnonzero((a >= 0) & (a != b))
    first = valid[np.unique(a[valid], return_index=True)[1]]
    for k in first:
        p = pools[a[k]]
        p.edge = (b[k], i[k], j[k], level[k])
        p.cost = loss * np.searchsorted(p.heights, level[k])
        if b[k] >= 0:
            pools[b[k]].incoming += 1

    ready = deque(p for p in pools.values() if not p.incoming)
    while ready:
        p = ready.popleft()
        p.release = max(0., p.supply-p.cost)
        if p.edge and p.edge[0] >= 0:
            other = pools[p.edge[0]]
            other.supply += p.release
            other.incoming -= 1
            if not other.incoming:
                ready.append(other)

    joins = []
    for key, p in pools.items():
        if not p.incoming or key > p.edge[0]:
            continue
        other = pools[p.edge[0]]
        if p.supply + other.supply >= p.cost + other.cost:
            joins.append(key)
        else:
            for src, dst in ((p, other), (other, p)):
                src.release = max(0., src.supply-src.cost)
                dst.supply += src.release
    return joins


def _lakes(h, sea, datum, r, loss, rank):
    pits = _roots(r).copy()
    pits[sea.ravel()[pits]] = -1
    owner = pits.copy()
    cells = np.flatnonzero(pits >= 0)
    groups = cells[np.argsort(pits[cells])]
    ids, start = np.unique(pits[groups], return_index=True)
    pools = {k: Pool(np.sort(h.ravel()[g]))
             for k, g in zip(ids, np.split(groups, start[1:]))}
    bridges = defaultdict(list)
    edges = _saddles(h, datum, pits, rank)
    while joins := _balance(pools, owner, edges, loss):
        remap = np.arange(h.size+1, dtype=np.int32)
        remap[-1] = -1
        for key in joins:
            p = pools[key]
            b, i, j, _ = p.edge
            # Mutual partners have one symmetric saddle. Keep the deepest
            # pit as the representative regardless of enumeration order.
            if (h.flat[b], rank[b]) < (h.flat[key], rank[key]):
                key, b = b, key
                p = pools[key]
            q = pools.pop(b)
            bridges[pits[i]].append((j, i))
            bridges[pits[j]].append((i, j))
            p.heights = np.sort(np.concatenate((p.heights, q.heights)))
            remap[b] = key
        owner = remap[owner]

    # Orient the merged pool's spanning tree toward its true exit. Reverse
    # only the submerged path from pit to pass, preserving all tributaries.
    def redirect(i, j):
        while True:
            nxt = r[i]
            r[i] = j
            if nxt == i:
                break
            i, j = nxt, i

    fields = {name: np.zeros(h.size) for name in ("loss", "overflow", "lake_depth_m")}
    fields["spill_m"] = np.full(h.size, np.nan)
    fields["spill_to"] = np.full(h.size, -1, np.int32)
    fields["basin"] = owner
    water = np.full(h.size+1, -np.inf)
    for key, p in pools.items():
        if p.edge:
            _, inside, outside, sill = p.edge
            fields["spill_m"][inside] = sill
            fields["spill_to"][inside] = outside
        else:
            sill = np.inf
        if p.release > 0:
            end = inside
            redirect(inside, outside)
            fields["overflow"][end] = p.release
            water[key] = sill
        else:
            end = key
            rank = min(int(p.supply/loss), len(p.heights)-1)
            water[key] = min(sill, p.heights[rank])
        fields["loss"][end] = p.supply-p.release
        queue = [(pits[end], -1)]
        while queue:
            here, parent = queue.pop()
            for i, j in bridges[here]:
                if pits[i] != parent:
                    redirect(i, j)
                    queue.append((pits[i], here))
    fields["lake_depth_m"] = np.maximum(0, water[owner]-h.ravel())
    return fields


def _facets(flow, datum, r, fields):
    """Resolve a downhill vector on the two triangles beside the D8 ray.

    Keep lake supply, spill paths and level routing intact. Within one
    pool catchment, a strictly lower head cannot return to the source.
    Direct marine slopes share owner -1 and may feed different mouths.
    """
    depth, basin = fields["lake_depth_m"], fields["basin"]
    h = flow.ravel()
    head = h + depth
    i = np.flatnonzero((depth == 0) & (fields["loss"] == 0) & (h > head[r]))
    nz, nx = flow.shape
    z, x = divmod(i, nx)
    rz, rx = divmod(r[i], nx)
    dz, dx = (rz-z+1) % nz-1, (rx-x+1) % nx-1
    diagonal = (dx*dz != 0)
    primary = (h[i]-head[r[i]]) / np.where(diagonal, np.sqrt(2.), 1.)
    alt = r.copy()
    best = np.zeros(i.size)
    # Rotate one eighth turn to either side, keeping integer offsets.
    for side in (-1, 1):
        az = np.sign(dz+side*dx)
        ax = np.sign(dx-side*dz)
        j = (z+az) % nz * nx + (x+ax) % nx
        slope = (h[i]-head[j]) / np.where(diagonal, 1., np.sqrt(2.))
        ok = (basin[j] == basin[i]) & (diagonal | (h[i] > datum) | (h[j] > datum))
        take = ok & (slope > best)
        best[take] = slope[take]
        alt[i[take]] = j[take]

    # Project the gradient on the two unit rays (dot product cos 45).
    # A negative second component means the steepest descent is on the
    # edge. Keep the primary dominant even if a lake raises its head.
    c = np.sqrt(.5)
    b = best-c*primary
    share = np.zeros_like(h)
    take = b > 1e-12 * primary
    share[i[take]] = np.minimum(.5, b[take]/((1-c)*(primary[take]+best[take])))
    alt[i[~take]] = r[i[~take]]
    return alt, share


def scatter(values, flux, i, r, alt, share):
    """Conservative transport of either water or sediment."""
    if alt is not None:
        part = share[i]*flux
        np.add.at(values, alt[i], part)
        flux = flux-part
    np.add.at(values, r[i], flux)


def batches(receiver, secondary=None):
    """Upstream to downstream nonterminal batches for scatter/gather solves."""
    r = receiver.ravel()
    live = np.flatnonzero(r != np.arange(r.size))
    count = np.bincount(r[live], minlength=r.size)
    if secondary is not None:
        alt = secondary.ravel()
        count += np.bincount(alt[live], minlength=r.size)
    layer = live[count[live] == 0]
    remaining = live.size
    while layer.size:
        yield layer
        remaining -= layer.size
        j = r[layer]
        if secondary is not None:
            j = np.concatenate((j, alt[layer]))
        np.subtract.at(count, j, 1)
        layer = np.unique(j[(count[j] == 0) & (r[j] != j)])
    if remaining:
        raise RuntimeError("cycle in drainage")


def route(height, datum, seeds, loss=LOSS, *, origin=None, facets=False, channel_cells=0):
    """Use a physical reference for residual ties, including level floors.

    The review runner has one designated seed. Callers with symmetric
    terrain and no unique seed can supply a co-moving (z, x) reference.
    """
    h = np.asarray(height, dtype=float, order="C")
    seeds = np.asarray(seeds, dtype=bool)
    if (h.ndim != 2 or h.shape != seeds.shape or not np.isfinite(h).all()
            or not np.isfinite(datum) or not np.isfinite(loss) or loss <= 0):
        raise ValueError("expected finite terrain, datum, matching marine seeds and positive loss")
    if channel_cells and (not facets or channel_cells < 2):
        raise ValueError("channel confinement needs facets and at least two cells")
    sea = connected(h, datum, seeds)
    flow = np.where(sea, datum, h)
    if origin is None:
        origin = divmod(_reference(h, seeds), h.shape[1])
    sites = np.arange(h.size, dtype=np.int32).reshape(h.shape)
    rank = np.roll(sites, origin, axis=(0, 1)).ravel()
    r = _downhill(flow, sea, datum, rank)
    fields = _lakes(flow, sea, datum, r, loss, rank)
    q = (~sea).ravel().astype(float)
    alt = share = None
    if facets:
        alt, share = _facets(flow, datum, r, fields)
        fields.update(secondary=alt, secondary_share=share)
    for i in batches(r, alt):
        if channel_cells:
            # Converging flow transitions from hillslope dispersion to a
            # confined channel. Upstream discharge is final in this layer.
            share[i] *= np.clip((channel_cells-q[i])/(.8*channel_cells), 0, 1)
        scatter(q, q[i]-fields["loss"][i], i, r, alt, share)
    if channel_cells:
        np.copyto(alt, r, where=share == 0)
    ends = fields["loss"] > 0
    if not np.allclose(q[ends]-fields["loss"][ends], fields["overflow"][ends],
                       rtol=0, atol=1e-6):
        raise RuntimeError("pool release disagrees with routed discharge")
    if not np.isclose(q[sea.ravel()].sum()+fields["loss"].sum(), (~sea).sum(), atol=1e-6, rtol=0):
        raise RuntimeError("runoff imbalance")
    if facets:
        # Remove summation round-off at exact equilibrium lake sinks.
        q[ends] = fields["loss"][ends] + fields["overflow"][ends]
    fields.update(receiver=r, outlet=_roots(r), runoff=q, marine=sea, seeds=seeds)
    return {k: a.reshape(h.shape) for k, a in fields.items()}


def main():
    parser = argparse.ArgumentParser(description="Route a frozen review checkpoint")
    parser.add_argument("run", type=Path)
    parser.add_argument("--facets", action="store_true")
    parser.add_argument("--channel-cells", type=int, default=0)
    parser.add_argument("--step", type=int)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    meta = json.loads((args.run/"metadata.json").read_text())
    step = meta["steps"] if args.step is None else args.step
    datum = meta["sea_level_m"]
    with np.load(args.run/f"t{step}.npz") as data:
        h = data["elevation_m"]
        base = data["tectonic_m"] if "tectonic_m" in data else h
        h.flags.writeable = False
        start = perf_counter()
        fields = route(h, datum, ocean_seed(base, datum), facets=args.facets,
                       channel_cells=args.channel_cells)
        elapsed = perf_counter()-start
        np.testing.assert_array_equal(data["elevation_m"], h)
    with args.out.open("xb") as out:
        np.savez_compressed(out, **fields, elevation_m=h, datum=datum, loss_rate=LOSS)
    print(args.out, elapsed, "seconds", np.isfinite(fields["spill_m"]).sum(), "pools",
          np.count_nonzero(fields["overflow"]), "spilling", "unchanged elevation")


if __name__ == "__main__":
    main()
