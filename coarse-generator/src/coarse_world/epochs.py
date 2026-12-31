"""A prescribed motion schedule with tensile failure inside existing plates."""
from dataclasses import replace

import numpy as np
from scipy.spatial import cKDTree

from .boundaries import MIN_NORMAL, normal_motion
from .connectivity import wrapped_labels
from .continents import CORE, INHERITED

PERIOD = 6
COMPASS = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]


def turn(seed, epoch, velocity, exempt):
    """One compass sector at most. Independent draws keep other plates stable."""
    result = velocity.copy()
    for p, v in enumerate(velocity):
        if p in exempt:
            continue
        rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(8, epoch, p)))
        offset = int(rng.integers(-1, 2))
        result[p] = COMPASS[(COMPASS.index(tuple(v)) + offset) % 8]
    return result


def pulls(grid, plates, velocity):
    """Opposing traction proxies from resolved, divergent faces.

    Only the component for which the parent is stationary can have faster
    neighbours receding on both sides within the one-cell motion bound.
    """
    sides = {}
    for axis in (0, 1):
        for sign in (-1, 1):
            peer = np.roll(plates, -sign, axis=1-axis)
            z, x = np.where((plates != peer) & (velocity[plates, axis] == 0)
                            & (velocity[peer, axis] == sign))
            a, b = plates[z, x], peer[z, x]
            speed, nx, nz = normal_motion(grid, plates, velocity, z, x, a, b)
            active = (speed < -MIN_NORMAL) & (sign * (nx, nz)[axis] > .45)
            for p in np.unique(a[active]):
                take = active & (a == p)
                sides[int(p), axis, sign] = np.column_stack([z[take], x[take]])
    return sides


def tension(grid, state, velocity):
    """Locate opposed stress fronts on the current wrapped partition."""
    sides = pulls(grid, state.plate_id, velocity)
    band = np.zeros(grid.shape, bool)
    fronts = {}
    for p, axis, sign in sorted(sides):
        if sign < 0 or (p, axis, -1) not in sides:
            continue
        points = np.argwhere(state.plate_id == p)
        edges = [sides[p, axis, d] for d in (-1, 1)]
        if min(map(len, edges)) < max(4, .10 * np.sqrt(len(points))):
            continue
        neg, pos = [cKDTree(e, boxsize=grid.shape).query(points)[0] for e in edges]
        band[tuple(points.T)] = np.abs(neg - pos) <= 6
        fronts[p] = (axis, edges)
    return band, fronts


def accumulate(grid, old, new, forcing, band):
    """Consecutive exposure travels with material. Gaps start at zero."""
    z, x = np.where(band & (new.birth_step < new.step))
    dest = z, x
    dx, dz = forcing.velocity_xz[new.plate_id[dest]].T
    src = grid.index(x-dx, z-dz)
    previous = old.rift_damage[src] if old.step % PERIOD else 0.
    # Damage is a dimensionless failure index. A rigid plate creates no
    # area or crust until actual relative motion opens the new boundary.
    rock = new.crust_type[dest]
    reference = np.where(rock, 35000., 7000.)
    thin = np.clip(1 - new.thickness_m[dest] / reference, -.5, .5)
    rate = .21 + .10 * thin + .10 * np.minimum(new.extension[dest], .7)
    if forcing.inheritance:
        rate += .04 * (new.seed_province[dest] == INHERITED)
        rate -= .06 * (new.seed_province[dest] == CORE)
    new.rift_damage[dest] = previous + np.clip(rate, 0, .25)


def detached(state, p, edges):
    """A mature cut must separate substantial portions of ONE parent body."""
    owner = state.plate_id == p
    failed = owner & (state.rift_damage >= 1)
    if not failed.any():
        return None
    before = wrapped_labels(owner)
    after = wrapped_labels(owner & ~failed)
    sizes = np.bincount(after.ravel())
    minimum = max(32, .12 * owner.sum())
    # Each side must contain a coherent block still attached to its own
    # pulling edge. A through-going bridge, even diagonal, prevents failure.
    bodies = []
    for edge in edges:
        ids, support = np.unique(after[tuple(edge.T)], return_counts=True)
        good = (ids > 0) & (sizes[ids] >= minimum) & (support >= 3)
        if good.sum() != 1:
            return None
        bodies.append(int(ids[good][0]))
    left, right = bodies
    if left == right:
        return None
    a, b = after == left, after == right
    if before[a][0] != before[b][0]:
        return None
    # The lesser body departs, ties go to the positive side. The failed
    # strip remains parent material and no parcel changes physical state.
    return (a, -1) if sizes[left] < sizes[right] else (b, 1)


def reorganize(grid, old, new, forcing, seed, events, turn_period=PERIOD, *, realized=None, sustained=False):
    if turn_period < PERIOD or turn_period % PERIOD:
        raise ValueError("motion epochs must span whole damage intervals")
    actual = forcing if realized is None else replace(forcing, velocity_xz=realized)
    band, fronts = tension(grid, new, forcing.velocity_xz if sustained else actual.velocity_xz)
    accumulate(grid, old, new, actual, band)
    if new.step % PERIOD:
        return forcing
    velocity = forcing.velocity_xz
    arcs = forcing.arcs
    exempt = set()
    for p, (axis, edges) in fronts.items():
        result = detached(new, p, edges)
        event = dict(step=new.step, parent=p, axis="xz"[axis],
                     mature_cells=int(((new.plate_id == p) & (new.rift_damage >= 1)).sum()))
        if result is None:
            events.append(dict(event, kind="no_split"))
            continue
        region, sign = result
        v = velocity[p].copy()
        if v[axis] != 0:
            events.append(dict(event, kind="no_split", reason="no free drive axis"))
            continue
        daughter = len(velocity)
        new.plate_id[region] = daughter
        v[axis] = sign
        velocity = np.vstack((velocity, v))
        if arcs is not None:
            arcs = replace(arcs, mean_age=np.append(arcs.mean_age, arcs.mean_age[p]))
        exempt.update((p, daughter))
        events.append(dict(event, kind="split", daughter=daughter, cells=int(region.sum()),
                           velocity_xz=v.tolist()))
    next_velocity = (turn(seed, new.step // turn_period, velocity, exempt)
                     if new.step % turn_period == 0 else velocity)
    return replace(forcing, velocity_xz=next_velocity, arcs=arcs)


def record(history, state, velocity):
    """State after step t. Velocities apply to the next interval."""
    p = state.plate_id
    pairs = set()
    for axis in (0, 1):
        q = np.roll(p, 1, axis=axis)
        edge = p != q
        a, b = p[edge], q[edge]
        pairs.update(zip(np.minimum(a, b).tolist(), np.maximum(a, b).tolist()))
    rows = history.setdefault("states", [])
    old_pairs = set(map(tuple, rows[-1]["contacts"])) if rows else pairs
    rows.append(dict(step=state.step, velocity_xz=velocity.tolist(),
                     areas=np.bincount(p.ravel(), minlength=len(velocity)).tolist(),
                     contacts=sorted(pairs), gained=sorted(pairs-old_pairs),
                     lost=sorted(old_pairs-pairs)))


def paths(history):
    """Cumulative unwrapped translations for every lineage, including ancestors."""
    states = history["states"]
    result = np.zeros((len(states), len(states[-1]["areas"]), 2), dtype=np.int64)
    for row in states[:-1]:
        t, v = row["step"], row["velocity_xz"]
        result[t+1, :len(v)] = result[t, :len(v)] + v
        for event in history["events"]:
            if event["kind"] == "split" and event["step"] == t+1:
                result[:t+2, event["daughter"]] = result[:t+2, event["parent"]]
    return result
