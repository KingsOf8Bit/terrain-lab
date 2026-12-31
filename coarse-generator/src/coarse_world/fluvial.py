"""One-way coupling to plate kinematics. No change to tectonic mass or drive."""
from dataclasses import dataclass
from time import perf_counter

import numpy as np

from .continents import CORE, INHERITED
from .drainage import LOSS, batches, connected, ocean_seed, route


@dataclass(frozen=True)
class Parameters:
    # Per tectonic time unit. A = contributing cells * pitch**2.
    erodibility: float = .006
    core_factor: float = .6
    inherited_factor: float = 1.4
    loss: float = LOSS
    settling_slope: float = .003
    settling_fraction: float = .22
    lake_trap: float = .85
    mouth_trap: float = .45
    plume_steps: int = 3
    bar_height_m: float = 2.
    major_cells: int = 200
    concentration: bool = False
    diffusivity: float = 0.  # square metres per model time

    @classmethod
    def suspended(cls):
        return cls(concentration=True, mouth_trap=.2, plume_steps=12)


def _incise(h, water, r, order, q, distance, k, dt):
    # n=1 implicit stream power. At a fixed lake shore or marine outlet
    # the receiving head is water level, never the submarine bed.
    bed = h.copy()
    strength = k * dt * np.sqrt(q) / distance
    for i in reversed(order):
        j = r[i]
        drop = np.maximum(0, h[i]-np.maximum(bed[j], water[j]))
        bed[i] -= drop * strength[i] / (1+strength[i])
    return bed


def _plume(flux, marine, steps):
    """Short conservative random walk. Blocked shares remain at the mouth."""
    for _ in range(steps):
        change = np.zeros_like(flux)
        for axis in (0, 1):
            for dx in (-1, 1):
                transfer = np.where(np.roll(marine, -dx, axis), flux * .2, 0.)
                change += np.roll(transfer, dx, axis) - transfer
        flux = flux + change
    return flux


def _creep(head, submerged, rate):
    """Conservative isotropic nine-point hillslope diffusion on the torus."""
    if not 0 <= rate <= .15:
        raise ValueError("reduce the surface interval for explicit diffusion")
    removed = np.zeros_like(head)
    added = np.zeros_like(head)
    for dz, dx, weight in ((1, 0, 4), (0, 1, 4), (1, 1, 1), (1, -1, 1)):
        delta = head - np.roll(head, (-dz, -dx), (0, 1))
        out = np.where(submerged, 0, np.maximum(delta, 0)) * (weight*rate/6)
        back = np.where(submerged, 0, np.roll(np.maximum(-delta, 0), (dz, dx), (0, 1))) * (weight*rate/6)
        removed += out + back
        added += np.roll(out, (dz, dx), (0, 1)) + np.roll(back, (-dz, -dx), (0, 1))
    return removed, added


def evolve(grid, height, datum, drainage, province, dt, p=Parameters()):
    """Return gross entrainment, deposition and cell-metre ledger for one step."""
    h = height.ravel().astype(float)
    d = {k: a.ravel() for k, a in drainage.items()}
    r, sea, depth = d["receiver"], d["marine"], d["lake_depth_m"]
    order = list(batches(r))
    z, x = np.indices(grid.shape).reshape(2, -1)
    distance = np.where((z != z[r]) & (x != x[r]), np.sqrt(2.), 1.)
    factor = np.select([province == CORE, province == INHERITED],
                       [p.core_factor, p.inherited_factor], default=1.)
    k = p.erodibility * factor.ravel()
    k[depth > 0] = 0
    water = np.where(sea, datum, np.where(depth > 0, h+depth, -np.inf))
    q = d["runoff"] - d["loss"]
    bed = _incise(h, water, r, order, q, distance, k, dt)
    erosion = h-bed
    load = erosion.copy()
    deposit = np.zeros_like(h)

    # Settle a share on gentle reaches, limited by the lowest tributary
    # head after incision. A fixed graph cannot resolve a new upstream dam.
    drop = np.maximum(0, bed-np.maximum(bed[r], water[r]))
    slope = drop/(grid.cell_blocks * distance)
    fraction = p.settling_fraction / (1 + slope/p.settling_slope)
    fraction[(depth > 0) | (d["loss"] > 0)] = 0
    if p.concentration:
        # Deposition proportional to outgoing concentration times channel
        # width (~sqrt Q). Solve with local implicit stream power using the
        # downstream incision predictor. E = E0 + beta D, D = f (in + E).
        strength = k * dt * np.sqrt(q) / distance
        beta = np.where(erosion > 0, strength/(1+strength), 0.)
        ratio = fraction / np.sqrt(np.maximum(q, 1.))
        fraction = ratio / (1 + ratio*(1-beta))
    room = np.full(h.size, np.inf)
    np.minimum.at(room, r, np.maximum(bed, water))
    room = np.maximum(0, room-bed)
    if p.concentration:
        room /= 1-beta

    # Mix the trapped load over the lake in proportion to accommodation.
    # At subcell lake areas use the first bed level above the pit, capped
    # by the divide. Unresolved excess at closed sinks is booked separately.
    pool = d["basin"]
    sinks = np.flatnonzero(d["loss"] > 0)
    space = depth.copy()
    capacity = np.bincount(pool+1, weights=space, minlength=h.size+1)
    small = sinks[(capacity[pool[sinks]+1] == 0) & (r[sinks] == sinks)]
    if small.size:
        floor = np.full(h.size+1, np.inf)
        floor[pool[small]+1] = h[small]
        higher = h > floor[pool+1]
        ceiling = np.full_like(floor, np.inf)
        np.minimum.at(ceiling, pool[higher]+1, h[higher])
        passes = np.isfinite(d["spill_m"])
        np.minimum.at(ceiling, pool[passes]+1, d["spill_m"][passes])
        space[small] = np.maximum(0, ceiling[pool[small]+1]-h[small])
        space[~np.isfinite(space)] = 0
        capacity[pool[small]+1] = space[small]

    trapped = np.zeros_like(capacity)
    if p.concentration:
        area = np.bincount(pool+1, weights=(depth > 0), minlength=h.size+1)
    for i in order:
        deposit[i] = np.minimum(room[i], fraction[i]*load[i])
        if p.concentration:
            extra = beta[i]*deposit[i]
            load[i] += extra
            erosion[i] += extra
        load[i] -= deposit[i]
        end = i[d["loss"][i] > 0]
        if end.size:
            group = pool[end]+1
            trap = p.lake_trap
            if p.concentration:
                # Well-mixed lake. Settling competes with flushing.
                settling = p.loss*area[group]
                trap = settling/(settling+q[end])
            trapped[group] = np.minimum(capacity[group], trap*load[end])
            load[end] -= trapped[group]
        np.add.at(load, r[i], load[i])

    closed = sinks[r[sinks] == sinks]
    group = pool[closed]+1
    trapped[group] = np.minimum(capacity[group], load[closed])
    unresolved = (load[closed]-trapped[group]).sum()
    reaches = deposit.sum()
    filled = np.divide(trapped, capacity, out=np.zeros_like(trapped), where=capacity > 0)
    deposit += space * filled[pool+1]

    delivery = np.where(sea, load, 0).reshape(grid.shape)
    plume = _plume(delivery, drainage["marine"], p.plume_steps)
    marine = np.minimum(plume.ravel()*p.mouth_trap, np.maximum(0, datum+p.bar_height_m-bed))
    deposit += marine
    offshore = delivery.sum()-marine.sum()
    creep = 0.
    if p.diffusivity:
        removed, added = _creep(np.maximum(h, water).reshape(grid.shape),
                                np.isfinite(water).reshape(grid.shape),
                                p.diffusivity * dt / grid.cell_blocks**2)
        erosion += removed.ravel()
        deposit += added.ravel()
        creep = removed.sum()
    residual = erosion.sum()-deposit.sum()-offshore-unresolved
    if abs(residual) > 1e-6:
        raise RuntimeError("sediment imbalance")
    budget = dict(mobilized=erosion.sum(), deposited=deposit.sum(), reaches=reaches,
                  lakes=trapped.sum(), mouths=marine.sum(), offshore=offshore,
                  unresolved=unresolved, residual=residual, creep=creep)
    return erosion.reshape(grid.shape), deposit.reshape(grid.shape), budget


class History:
    """Track incision into rock and removable sediment on surviving columns."""

    def __init__(self, grid, datum, base, parameters=Parameters()):
        self.grid, self.datum, self.p = grid, datum, parameters
        self.base = base
        self.cut = np.zeros(grid.shape)
        self.stock = np.zeros(grid.shape)
        self.rows = []
        self.trunks = None
        self.receiver_id = None

    @property
    def height(self):
        return self.base - self.cut + self.stock

    def _carry(self, old, state, motion, trace):
        keep = trace["loss_cause"] == 0
        z, x = np.where(keep)
        dx, dz = motion.velocity_xz[old.plate_id[keep]].T
        target = self.grid.index(x+dx, z+dz)
        if not np.array_equal(old.crust_id[keep], state.crust_id[target]):
            raise RuntimeError("surface carrier mismatch")
        removed = self.stock[~keep].sum()
        for a in (self.cut, self.stock):
            values = a[keep]
            a.fill(0)
            a[target] = values
        base = state.elevation()
        rise = np.zeros_like(base)
        rise[target] = base[target]-self.base[keep]
        self.base = base
        if self.trunks is not None:
            for a in (self.trunks, self.receiver_id):
                values = a[keep]
                a.fill(0)
                a[target] = values
        return removed, rise

    def advance(self, old, state, motion, trace, substeps):
        start = perf_counter()
        previous = self.stock.sum()
        removed, rise = self._carry(old, state, motion, trace)
        carry_time = perf_counter()-start
        self.erosion = np.zeros_like(self.cut)
        self.deposit = np.zeros_like(self.cut)
        for sub in range(substeps):
            start = perf_counter()
            h = self.height
            seeds = ocean_seed(self.base, self.datum)
            d = route(h, self.datum, seeds, self.p.loss)
            routed = perf_counter()
            eroded, placed, row = evolve(self.grid, h, self.datum, d, state.seed_province,
                                         1/substeps, self.p)
            recycled = np.minimum(self.stock, eroded)
            self.cut += eroded-recycled
            self.stock += placed-recycled
            self.erosion += eroded
            self.deposit += placed
            updated = perf_counter()
            sea = connected(self.height, self.datum, seeds)
            flooded = sea & ~d["marine"]
            isolated = d["marine"] & ~sea & (self.height <= self.datum)
            balance = previous - removed + placed.sum() - recycled.sum() - self.stock.sum()
            if abs(balance) > 1e-6 or self.stock.min() < -1e-8:
                raise RuntimeError("sediment stock imbalance")
            row.update(step=state.step, sub=sub, recycled=recycled.sum(), retired=removed,
                       stock=self.stock.sum(), stock_error=balance, marine=sea.mean(),
                       flooded=flooded.sum(), exposed=(d["marine"] & ~sea).sum()-isolated.sum(),
                       isolated=isolated.sum(), carry_s=carry_time, routing_s=routed-start,
                       update_s=updated-routed, flooding_s=perf_counter()-updated)
            major = (~d["marine"] & (d["lake_depth_m"] == 0) &
                     (d["runoff"]-d["loss"] >= self.p.major_cells))
            ids = state.crust_id.ravel()[d["receiver"]]
            prior = self.trunks if self.trunks is not None else np.zeros_like(major)
            rising = prior & (rise > 1)
            same = major & rising & (ids == self.receiver_id) if self.trunks is not None else rising
            row.update(major=major.sum(), prior=prior.sum(), retained=(prior & major).sum(),
                       rising=rising.sum(), same_link=same.sum(), rise_m=rise[same].sum(),
                       net_cut_m=(eroded-placed)[same].sum(),
                       kept_pace=(same & (eroded-placed >= rise)).sum())
            self.trunks, self.receiver_id = major, ids
            self.rows.append(row)
            previous = self.stock.sum()
            removed = carry_time = 0.
            rise.fill(0)

    def fields(self):
        return dict(tectonic_m=self.base, cut_m=self.cut, sediment_m=self.stock,
                    erosion_m=getattr(self, "erosion", np.zeros_like(self.cut)),
                    deposition_m=getattr(self, "deposit", np.zeros_like(self.cut)))
