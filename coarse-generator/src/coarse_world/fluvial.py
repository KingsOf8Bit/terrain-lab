"""One-way coupling to plate kinematics. No change to tectonic mass or drive."""
from dataclasses import dataclass
from time import perf_counter

import numpy as np

from .continents import CORE, INHERITED
from .drainage import LOSS, batches, connected, ocean_seed, route, scatter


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
    area_settling: bool = False
    facets: bool = False
    channel_cells: int = 0
    valley_width: bool = False
    shelf_settling: bool = False
    folds: bool = False
    subsidence: bool = False
    platform_trap: bool = False
    graded_reserve: bool = False

    @classmethod
    def suspended(cls):
        return cls(concentration=True, mouth_trap=.2, plume_steps=12)


def _valley_forcing(power, drainage):
    """Approximate a moving channel's work on cell-mean heights.

    Exchange the stream power factor sqrt(Q) over one binomial footprint
    (sigma 0.71 cells). Reject transfers into water or across lake divides.
    Water and sediment themselves always use the unfiltered graph.
    """
    basin = drainage["basin"]
    active = (~drainage["marine"] & (drainage["lake_depth_m"] == 0)
              & (drainage["loss"] == 0))
    source = power.reshape(active.shape)
    result = source.copy()
    for dz, dx, weight in ((1, 0, 2), (0, 1, 2), (1, 1, 1), (1, -1, 1)):
        offset = (dz, dx)
        pair = (active & np.roll(active, offset, (0, 1))
                & (basin == np.roll(basin, offset, (0, 1))))
        flux = (source-np.roll(source, offset, (0, 1))) * (weight/16) * pair
        result += np.roll(flux, (-dz, -dx), (0, 1))-flux
    return result.ravel()


def _incise(h, water, r, order, strength):
    # n=1 implicit stream power. At a fixed lake shore or marine outlet
    # the receiving head is water level, never the submarine bed.
    bed = h.copy()
    for i in reversed(order):
        j = r[i]
        drop = np.maximum(0, h[i]-np.maximum(bed[j], water[j]))
        bed[i] -= drop * strength[i] / (1+strength[i])
    return bed


def _incise_facets(h, water, order, r, alt, kdt, w1, w2):
    """Solve E = a [drop1-E]+ + b [drop2-E]+, including dry branches."""
    bed = h.copy()
    strength = np.zeros_like(h)
    for i in reversed(order):
        j, l = r[i], alt[i]
        u = h[i]-np.maximum(bed[j], water[j])
        v = h[i]-np.maximum(bed[l], water[l])
        a, b = kdt[i]*w1[i], kdt[i]*w2[i]
        # If one head would be overtopped, that branch contributes zero.
        both = (a*u+b*v)/(1+a+b)
        a = np.where(u > both, a, 0.)
        b = np.where(v > both, b, 0.)
        strength[i] = a+b
        bed[i] -= (a*u+b*v)/(1+a+b)
    return bed, strength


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


def _shelf(flux, wet, depth):
    """Second settling opportunity for suspended export in shallow water.

    A lazy random walk exchanges one fifth per wet face. Reflect at land
    and let excess leave the represented sediment field after 36 moves.
    """
    neighbors = [(axis, step) for axis in (0, 1) for step in (-1, 1)]
    count = sum(np.roll(wet, step, axis).astype(float) for axis, step in neighbors)
    stay = 5.-count
    deposit = np.zeros_like(flux)
    room = np.maximum(0., depth-60.)
    for _ in range(6):
        for _ in range(6):
            total = flux*stay
            for axis, step in neighbors:
                total += np.roll(flux, step, axis)
            flux = np.where(wet, .2*total, 0.)
        # Declining capture on the continental slope. Leave accommodation
        # above the deposit for the ordinary mouth and coastal processes.
        trap = .25*np.clip((1400.-depth+deposit)/800., 0., 1.)
        take = np.minimum(room-deposit, flux*trap)
        deposit += take
        flux -= take
    return deposit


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


def _settle_by_area(space, group, trapped):
    """Mix uniformly over wetted area, redistributing at shallow limits."""
    cells = np.flatnonzero(space > 0)
    cells = cells[np.argsort(group[cells])]
    out = np.zeros_like(space)
    ids, starts = np.unique(group[cells], return_index=True)
    for key, chunk in zip(ids, np.split(cells, starts[1:])):
        room = space[chunk]
        thickness = trapped[key]/len(chunk)
        if thickness > room.min():
            # Find the first unsaturated depth after filling shallower cells.
            shallow = np.sort(room)
            rest = trapped[key] - np.r_[0., shallow[:-1].cumsum()]
            thickness = np.max(rest / np.arange(len(chunk), 0, -1))
        out[chunk] = np.minimum(room, thickness)
    return out


def evolve(grid, height, datum, drainage, province, dt, p=Parameters(), *,
           details=None, exposure=None, accommodation=None):
    """Return gross entrainment, deposition and cell-metre ledger for one step."""
    h = height.ravel().astype(float)
    d = {k: a.ravel() for k, a in drainage.items()}
    r, sea, depth = d["receiver"], d["marine"], d["lake_depth_m"]
    alt, share = d.get("secondary"), d.get("secondary_share")
    order = list(batches(r, alt))
    z, x = np.indices(grid.shape).reshape(2, -1)
    distance = np.where((z != z[r]) & (x != x[r]), np.sqrt(2.), 1.)
    factor = np.select([province == CORE, province == INHERITED],
                       [p.core_factor, p.inherited_factor], default=1.)
    if exposure is not None:
        factor *= exposure
    k = p.erodibility * factor.ravel()
    k[depth > 0] = 0
    water = np.where(sea, datum, np.where(depth > 0, h+depth, -np.inf))
    q = d["runoff"] - d["loss"]
    power = np.sqrt(q)
    if p.valley_width:
        power = _valley_forcing(power, drainage)
    kdt = k * dt * power
    if alt is None:
        strength = kdt / distance
        bed = _incise(h, water, r, order, strength)
    else:
        second = np.where((z != z[alt]) & (x != x[alt]), np.sqrt(2.), 1.)
        w1, w2 = (1-share)/distance, share/second
        bed, strength = _incise_facets(h, water, order, r, alt, kdt, w1, w2)
    erosion = h-bed
    load = erosion.copy()
    deposit = np.zeros_like(h)

    # Settle a share on gentle reaches, limited by the lowest tributary
    # head after incision. A fixed graph cannot resolve a new upstream dam.
    drop = np.maximum(0, bed-np.maximum(bed[r], water[r]))
    slope = drop/(grid.cell_blocks * distance)
    if alt is not None:
        other = np.maximum(0, bed-np.maximum(bed[alt], water[alt]))
        slope = (w1*drop+w2*other)/grid.cell_blocks
    fraction = p.settling_fraction / (1 + slope/p.settling_slope)
    fraction[(depth > 0) | (d["loss"] > 0)] = 0
    if p.concentration:
        # Deposition proportional to outgoing concentration times channel
        # width (~sqrt Q). Solve with local implicit stream power using the
        # downstream incision predictor. E = E0 + beta D, D = f (in + E).
        beta = np.where(erosion > 0, strength/(1+strength), 0.)
        ratio = fraction / np.sqrt(np.maximum(q, 1.))
        fraction = ratio / (1 + ratio*(1-beta))
    room = np.full(h.size, np.inf)
    np.minimum.at(room, r, np.maximum(bed, water))
    if alt is not None:
        np.minimum.at(room, alt, np.maximum(bed, water))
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
        # A closed subcell lake can occupy a level floor. Every tied
        # bottom cell is a lake receiver, not a serial settling reach.
        bottom = h == floor[pool+1]
        fraction[bottom] = 0
        space[bottom] = np.maximum(0, ceiling[pool[bottom]+1]-h[bottom])
        space[~np.isfinite(space)] = 0
        capacity = np.bincount(pool+1, weights=space, minlength=h.size+1)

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
        scatter(load, load[i], i, r, alt, share)

    closed = sinks[r[sinks] == sinks]
    group = pool[closed]+1
    trapped[group] = np.minimum(capacity[group], load[closed])
    unresolved = (load[closed]-trapped[group]).sum()
    reaches = deposit.sum()
    if details is not None:
        details["reach"] = deposit.copy()
    if p.area_settling:
        lake = _settle_by_area(space, pool+1, trapped)
    else:
        filled = np.divide(trapped, capacity, out=np.zeros_like(trapped), where=capacity > 0)
        lake = space * filled[pool+1]
    deposit += lake

    delivery = np.where(sea, load, 0).reshape(grid.shape)
    plume = _plume(delivery, drainage["marine"], p.plume_steps)
    marine = np.minimum(plume.ravel()*p.mouth_trap, np.maximum(0, datum+p.bar_height_m-bed))
    if p.platform_trap:
        # Load from actual river mouths. Preserve room in subsiding water
        # even under sustained supply. Keep shallow shoals and deep channels.
        reserve = np.clip(accommodation/100., 0., 1.)
        # Compare the constant cutoff with a reserve that increases
        # continuously with deflection (85 m at 250 m of sag).
        depth_limit = 85.
        if p.graded_reserve:
            sag = accommodation.ravel()
            depth_limit = 45.+80.*sag/(250.+sag)
        room = np.maximum(0., datum-bed-depth_limit)
        marine = marine*(1-reserve.ravel())+np.minimum(marine,room)*reserve.ravel()
        available = plume.ravel()-marine
        trap = reserve.ravel()*np.clip((bed-datum+550.)/300., 0., 1.)
        extra = np.minimum(np.maximum(0., room-marine), .75*trap*available)
        marine += extra
    deposit += marine
    offshore = delivery.sum()-marine.sum()
    if p.shelf_settling:
        shelf = _shelf(plume-marine.reshape(grid.shape), drainage["marine"],
                       (datum-bed-marine).reshape(grid.shape))
        deposit += shelf.ravel()
        offshore -= shelf.sum()
        if details is not None:
            details["shelf"] = shelf.ravel()
    if details is not None and p.platform_trap:
        details.update(graph=drainage, channel_erosion=erosion.copy(), outgoing=load.copy(),
                       plume=plume.ravel(), capture=extra)
    creep = 0.
    if p.diffusivity:
        removed, added = _creep(np.maximum(h, water).reshape(grid.shape),
                                np.isfinite(water).reshape(grid.shape),
                                p.diffusivity * dt / grid.cell_blocks**2)
        erosion += removed.ravel()
        deposit += added.ravel()
        creep = removed.sum()
    if details is not None:
        details.update(lake=lake, mouth=marine, delivery=delivery.ravel(),
                       creep=added.ravel() if p.diffusivity else np.zeros_like(h))
    residual = erosion.sum()-deposit.sum()-offshore-unresolved
    if abs(residual) > 1e-6:
        raise RuntimeError("sediment imbalance")
    budget = dict(mobilized=erosion.sum(), deposited=deposit.sum(), reaches=reaches,
                  lakes=trapped.sum(), mouths=marine.sum(), offshore=offshore,
                  unresolved=unresolved, residual=residual, creep=creep)
    if p.platform_trap:
        budget["platform_capture"] = extra.sum()
    if p.shelf_settling:
        budget["shelf"] = shelf.sum()
    return erosion.reshape(grid.shape), deposit.reshape(grid.shape), budget


class History:
    """Track incision into rock and removable sediment on surviving columns."""

    def __init__(self, grid, datum, base, parameters=Parameters(), *, massifs=None,
                 arc_build_time=None):
        from .provinces import Structure
        if parameters.platform_trap and not parameters.subsidence:
            raise ValueError("platform trapping needs subsidence")
        self.structure = Structure(grid, parameters.folds, parameters.subsidence)
        self.massifs = massifs
        self.volcanism = None
        if arc_build_time is not None:
            from .volcanism import Construction
            self.volcanism = Construction(grid, arc_build_time)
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
        base = state.elevation(include_arc=self.volcanism is None)
        if self.massifs:
            base += self.massifs.relief(state, base, self.datum)
        if self.volcanism is not None:
            self.volcanism.advance(state, motion.dt, trace["loss_cause"], keep, target,
                                   mainland=motion.arcs is not None and motion.arcs.mainland)
            base += self.volcanism.gross
        sag = self.structure.advance(old, state, motion, trace, keep, target)
        if sag is not None:
            base -= sag
        rise = np.zeros_like(base)
        rise[target] = base[target]-self.base[keep]
        self.base = base
        if self.trunks is not None:
            for a in (self.trunks, self.receiver_id):
                values = a[keep]
                a.fill(0)
                a[target] = values
        return removed, rise

    def advance(self, old, state, motion, trace, substeps, *, details=None):
        start = perf_counter()
        previous = self.stock.sum()
        removed, rise = self._carry(old, state, motion, trace)
        self.erosion = np.zeros_like(self.cut)
        self.deposit = np.zeros_like(self.cut)
        self.mean_flow = np.zeros_like(self.cut)
        self.mean_mouth = np.zeros_like(self.cut)
        self.mean_overflow = np.zeros_like(self.cut)
        seeds = ocean_seed(self.base, self.datum)
        carry_time = perf_counter()-start
        for sub in range(substeps):
            start = perf_counter()
            h = self.height
            d = route(h, self.datum, seeds, self.p.loss, facets=self.p.facets,
                      channel_cells=self.p.channel_cells)
            if sub == 0:
                self.start_marine = d["marine"]
            self.mean_flow += (d["runoff"]-d["loss"])/substeps
            self.mean_mouth += np.where(d["marine"], d["runoff"], 0)/substeps
            self.mean_overflow += d["overflow"]/substeps
            routed = perf_counter()
            options = {} if details is None else {"details": details}
            if self.p.folds:
                options["exposure"] = self.structure.exposure(self.cut, self.stock, self.volcanism)
            if self.p.platform_trap:
                options["accommodation"] = self.structure.fields["subsidence_m"]
            eroded, placed, row = evolve(self.grid, h, self.datum, d, state.seed_province,
                                         1/substeps, self.p, **options)
            recycled = np.minimum(self.stock, eroded)
            if self.volcanism is not None:
                self.volcanism.erode(eroded-recycled)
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
            # Compare the same phase of successive tectonic steps. Report
            # the full interval's net change on its first ledger row.
            row.update(major=0, prior=0, retained=0, rising=0, same_link=0,
                       rise_m=0., net_cut_m=0., kept_pace=0,
                       interval_isolated=0, interval_flooded=0)
            if sub == 0:
                major = (~d["marine"] & (d["lake_depth_m"] == 0) &
                         (d["runoff"]-d["loss"] >= self.p.major_cells))
                ids = state.crust_id.ravel()[d["receiver"]]
                prior = self.trunks if self.trunks is not None else np.zeros_like(major)
                rising = prior & (rise > 1)
                same = major & rising & (ids == self.receiver_id) if self.trunks is not None else rising
                row.update(major=major.sum(), prior=prior.sum(), retained=(prior & major).sum(),
                           rising=rising.sum(), same_link=same.sum(), rise_m=rise[same].sum())
                self.trunks, self.receiver_id = major, ids
            self.rows.append(row)
            previous = self.stock.sum()
            removed = carry_time = 0.
        if self.volcanism is not None:
            self.volcanism.finish()
        net = self.erosion-self.deposit
        self.rows[-substeps].update(
            net_cut_m=net[same].sum(), kept_pace=(same & (net >= rise)).sum(),
            interval_isolated=(self.start_marine & ~sea & (self.height <= self.datum)).sum(),
            interval_flooded=(~self.start_marine & sea).sum())

    def interval_fields(self):
        """Flow used to evolve the last tectonic interval, before each update."""
        empty = np.zeros_like(self.cut)
        return dict(mean_discharge=getattr(self, "mean_flow", empty),
                    mean_mouth=getattr(self, "mean_mouth", empty),
                    mean_overflow=getattr(self, "mean_overflow", empty),
                    marine_before=getattr(self, "start_marine", empty.astype(bool)))

    def fields(self):
        extra = self.volcanism.fields() if self.volcanism is not None else {}
        extra.update(self.structure.fields)
        resistance = self.structure.exposure(self.cut, self.stock, self.volcanism)
        if resistance is not None:
            extra["erodibility_ratio"] = resistance
        return dict(tectonic_m=self.base, cut_m=self.cut, sediment_m=self.stock,
                    erosion_m=getattr(self, "erosion", np.zeros_like(self.cut)),
                    deposition_m=getattr(self, "deposit", np.zeros_like(self.cut)), **extra)
