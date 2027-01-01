"""Prescribed translations, ocean-floor creation and continental shortening."""

from dataclasses import dataclass, replace

import numpy as np

from . import epochs, margins
from .arcs import OceanArcs, arc_forcing, resolve_pairs
from .boundaries import BREAKUP, REPAIR, SPREADING, STRETCHED, boundary_types, contacts
from .continents import ACTIVE, CORE, INHERITED, assemblies, inheritance
from .extension import fill_openings
from .grid import Grid
from .subduction import Subduction, apply as apply_subduction, swept_slabs
from .shortening import Processes, TRACKED, emplace
from .surface import periodic_noise
from .transport import Parcels, ocean_elevation, routes


@dataclass(frozen=True)
class World(Parcels):
    crust_type: np.ndarray  # 0 oceanic, 1 continental
    thickness_m: np.ndarray
    uplift_m: np.ndarray
    seed_province: np.ndarray
    deformation_age: np.ndarray  # -1 means no known deformation
    extension: np.ndarray  # accumulated natural log of areal stretch
    birth_source: np.ndarray | None = None
    trench_m: np.ndarray | None = None
    belt_m: np.ndarray | None = None
    arc_m: np.ndarray | None = None
    rift_damage: np.ndarray | None = None

    def __post_init__(self):
        if self.birth_source is None:
            object.__setattr__(self, "birth_source", np.zeros_like(self.crust_type))
        for key in ("trench_m", "belt_m", "arc_m", "rift_damage"):
            if getattr(self, key) is None:
                object.__setattr__(self, key, np.zeros_like(self.thickness_m))

    @property
    def birth_step(self):
        return self.crust_id // self.crust_id.size

    @property
    def new_ocean(self):
        return (self.birth_source == BREAKUP) | (self.birth_source == SPREADING)

    @property
    def province(self):
        return np.where(self.deformation_age == 0, ACTIVE, self.seed_province)

    def elevation(self, *, include_arc=True):
        # Thickness already includes the increments recorded in uplift_m.
        ocean = ocean_elevation(self.age_steps, (self.thickness_m - 7000) * 0.5)
        land = (self.thickness_m - 32_000) * 0.14
        # Regional support across adjacent cells. Never smooth material fields.
        base = _triangular_mean(np.where(self.crust_type, land, ocean), 1)
        rock = base + self.trench_m + self.belt_m
        return rock + self.arc_m if include_arc else rock


@dataclass(frozen=True, kw_only=True)
class LayeredWorld(World):
    buried_m: np.ndarray
    original_m: np.ndarray
    buried_original_m: np.ndarray


@dataclass(frozen=True, kw_only=True)
class MarginWorld(LayeredWorld):
    rift_heat: np.ndarray      # recent fractional thinning, including failed rifts
    margin_heat: np.ndarray    # portion confirmed by actual breakup
    expressed_heat: np.ndarray  # delayed surface response
    last_rupture: np.ndarray   # diagnostic, 0 if none, -1 for mixed inheritance

    def margin_support(self):
        return _triangular_mean(margins.AMPLITUDE_M * self.expressed_heat, 1)

    def elevation(self, *, include_arc=True):
        return super().elevation(include_arc=include_arc) + self.margin_support()


def with_margins(world):
    """Opt in before the first step. Old checkpoints lack the cooling history."""
    if world.step != 0:
        raise ValueError("margin response needs a full history from step zero")
    empty = np.zeros_like(world.thickness_m)
    return MarginWorld(**vars(layered(world)), rift_heat=empty, margin_heat=empty.copy(),
                       expressed_heat=empty.copy(), last_rupture=np.zeros(empty.shape, dtype=np.int32))


def layered(world):
    if isinstance(world, LayeredWorld):
        return world
    empty = np.zeros_like(world.thickness_m)
    return LayeredWorld(**vars(world), buried_m=empty, buried_original_m=empty.copy(),
                        original_m=world.thickness_m*world.crust_type)


@dataclass(frozen=True)
class Forcing:
    velocity_xz: np.ndarray
    ridge_thickness_m: np.ndarray
    site_id: np.ndarray  # fixed coordinates for assigning cut-independent birth IDs
    collision: str = "structured"
    inheritance: bool = True
    extension: bool = True
    raster_only: bool = False  # reproduce the pre-kinematics experiment
    subduction: Subduction | None = None
    arcs: OceanArcs | None = None
    dt: float = 1
    command_xz: np.ndarray | None = None
    face_relief: bool = False

    processes: Processes = Processes()
    ridge_quadrature: np.ndarray | None = None
    passive_only: bool = False
    sampling_scale: float = 1.

    @property
    def physical_velocity(self):
        return self.velocity_xz if self.command_xz is None else self.command_xz


@dataclass(frozen=True)
class Config:
    layout: str = "hierarchy"
    assemblies: int = 5
    fragments: int = 10
    collision: str = "structured"
    inheritance: bool = True
    extension: bool = True
    raster_only: bool = False
    subduction: Subduction | None = None
    ocean_arcs: bool = False
    reorganize: bool = False
    face_relief: bool = False


def partition(grid, seed, *, weighted=False):
    """Periodic Voronoi cells with spaced sites and a gentle coordinate warp."""
    sites, warp_x, warp_z = seed.spawn(3)
    rng = np.random.default_rng(sites)
    z, x = np.indices(grid.shape)
    amplitude = min(grid.shape) * 0.03
    wx = x + amplitude * np.tanh(periodic_noise(grid, warp_x, 550_000))
    wz = z + amplitude * np.tanh(periodic_noise(grid, warp_z, 550_000))
    distance = np.full(grid.shape, np.inf)
    plates = np.zeros(grid.shape, dtype=np.int16)
    distances = []
    for plate in range(8):
        # Sample well-separated sites without forcing equal areas.
        candidates = np.flatnonzero(distance >= 0.4 * distance.max())
        row, col = divmod(rng.choice(candidates), grid.nx)
        dx, dz = grid.displacement(wx - wx[row, col], wz - wz[row, col])
        d2 = dx**2 + dz**2
        if weighted:
            distances.append(d2)
        closer = d2 < distance
        plates[closer] = plate
        distance[closer] = d2[closer]
    if weighted:
        from .origins import weighted_partition
        return weighted_partition(distances, seed.spawn(1)[0])
    return plates


def initialize(grid: Grid, seed: int, config=Config(), *, clustered=False, wider=False,
               processes=Processes(), blocks=False, weighted_plates=False, labels=None):
    if min(grid.shape) < 4:
        raise ValueError("tectonics needs at least four cells per axis")
    sites, motion, cores, relief, ages, ridge, history = np.random.SeedSequence(seed).spawn(7)
    plates = partition(grid, sites, weighted=weighted_plates)
    directions = [(x, z) for x in (-1, 0, 1) for z in (-1, 0, 1) if x or z]
    velocity = np.random.default_rng(motion).permutation(directions)

    # Crust has its own periodic fields, independent of all the Voronoi sites.
    if config.layout == "legacy":
        core = periodic_noise(grid, cores, 1_100_000)
    else:
        core = assemblies(grid, cores, config.assemblies, config.fragments,
                          hierarchy=config.layout == "hierarchy", clustered=clustered, wider=wider,
                          varied=processes.varied_shapes, blocks=blocks, labels=labels)
    detail = np.tanh(periodic_noise(grid, relief, 200_000))
    core = core + processes.core_offset
    continental = core > 0.15
    provinces, deformation_age = inheritance(grid, history, core, continental)
    source = 7000 + 1100 * np.tanh(periodic_noise(grid, ridge))
    thickness = np.where(continental,
                         29_000 + 11_000 * np.tanh(core - 0.15) + 1700 * detail,
                         source)
    age = np.rint(90 + 60 * np.tanh(periodic_noise(grid, ages))).astype(np.int64)
    age[continental] += 200
    # Start with young ocean floor near openings, as in the controlled ridge.
    # Relax an age ceiling from first-step vacancies over wrapped neighbors.
    z, x = np.indices(grid.shape)
    dx, dz = np.moveaxis(velocity[plates], -1, 0)
    ceiling = np.zeros(grid.shape, dtype=np.int64)
    ceiling[grid.index(x + dx, z + dz)] = 150
    for _ in range(50):
        for axis in (0, 1):
            adjacent = np.minimum(np.roll(ceiling, 1, axis), np.roll(ceiling, -1, axis))
            ceiling = np.minimum(ceiling, adjacent + 3)
    age[~continental] = np.minimum(age, ceiling)[~continental]
    ids = np.arange(plates.size).reshape(grid.shape)
    world = World(0, plates, ids, age, continental.astype(np.uint8), thickness,
                  np.zeros(grid.shape), provinces, deformation_age, np.zeros(grid.shape))
    arcs = arc_forcing(grid, world, len(velocity), seed) if config.ocean_arcs else None
    if processes.underthrust:
        world = layered(world)
    quadrature = None
    if processes.evolving_supply:
        quadrature = periodic_noise(grid, np.random.SeedSequence(seed, spawn_key=(11,))).ravel()
    return world, Forcing(velocity, source, ids.copy(), config.collision, config.inheritance,
                          config.extension, config.raster_only, config.subduction, arcs,
                          face_relief=config.face_relief, processes=processes, ridge_quadrature=quadrature)


def _triangular_mean(field, radius):
    """Two periodic box averages per axis, with support out to 2 * radius."""
    offsets = range(-radius, radius + 1)
    for axis in (0, 1):
        for _ in range(2):
            field = sum(np.roll(field, d, axis=axis) for d in offsets) / len(offsets)
    return field


def _distribute(load, weight, radius, min_support=0):
    support = _triangular_mean(weight, radius)
    # With almost no receiving capacity, renormalizing to the full load
    # concentrates it at the last eligible cells of the square stencil.
    # Unplaced shortening remains in the existing cap_loss_m budget.
    if min_support:
        support = np.maximum(support, min_support)
    normalized = np.divide(load, support, out=np.zeros_like(load), where=support > 0)
    return weight * _triangular_mean(normalized, radius)


def _accept(offer, capacity):
    ratio = np.divide(offer, capacity, out=np.zeros_like(offer), where=capacity > 0)
    return np.where(capacity > 0, offer / np.hypot(1, ratio), 0)


def _capacity(world, use_inheritance, variable=False):
    land = world.crust_type.astype(bool)
    # Limit shortening relative to each parcel's own undeformed thickness.
    # Resistant cores transfer compression toward weaker inherited belts.
    gain = world.uplift_m / .14
    original = world.thickness_m - gain
    limit = .55
    if variable:
        # Stronger thick cores take less permanent shortening. Use the
        # pre-gain column, so hardening does not erase earlier relief.
        limit = .55 - .34 * np.clip((original - 35000) / 6500, 0, 1)
    room = np.minimum(65_000 - world.thickness_m, limit * original - gain)
    capacity = np.where(land, np.maximum(room, 0), 0)
    compliance = np.where(world.seed_province == CORE, .55,
                          np.where(world.seed_province == INHERITED, 1.8, 1.0))
    if not use_inheritance:
        compliance = 1.0
    return capacity, compliance


def _apply_gain(world, added):
    world.thickness_m[:] += added
    world.uplift_m[:] += 0.14 * added
    world.deformation_age[added >= 100] = 0


def _thicken(world, load, collision, use_inheritance):
    """Keep the exact legacy response for replay and isolate the two changes."""
    land = world.crust_type.astype(bool)
    if collision == "legacy":
        capacity = np.where(land, 65_000 - world.thickness_m, 0)
        added = np.minimum(_distribute(load, capacity**2, 11), capacity)
    else:
        capacity, compliance = _capacity(world, use_inheritance)
        weight = capacity**2 * compliance
        # Local shortening plus a broader response in the flanks. Approach
        # capacity continuously instead of clipping the whole crest to one value.
        floor = 1000.0**2 if collision == "limited-support" else 0
        offer = .3 * _distribute(load, weight, 4, floor) + .7 * _distribute(load, weight, 11, floor)
        added = _accept(offer, capacity)
        # Give rejected shortening one more opportunity in the flanks.
        remaining = np.where(offer > 0, np.maximum(0, capacity - added), 0)
        transfer = _distribute(offer - added, remaining**2 * compliance, 11, floor)
        added += _accept(transfer, remaining)
    _apply_gain(world, added)
    return added


def advance(grid: Grid, old: World, forcing: Forcing, trace=None):
    """Forward-map each parcel once. No plate sites are used after initialization."""
    z, x = np.indices(grid.shape)
    dx, dz = np.moveaxis(forcing.velocity_xz[old.plate_id], -1, 0)
    sweep = swept_slabs(grid, old, forcing) if forcing.subduction else None
    src, dst = routes(grid, x, z, dx, dz)
    count = len(forcing.velocity_xz)
    # Each plate translates rigidly, so at most one arrival per plate.
    # Continental parcels win mixed overlaps. Alternate ID priority to avoid
    # giving the same side every column along a sustained collision.
    order = old.plate_id if int(old.step * forcing.dt) % 2 == 0 else count - 1 - old.plate_id
    rank = order + count * (old.crust_type == 0)
    best = np.full(grid.shape, 2 * count)
    np.minimum.at(best, dst, rank)
    arrivals = np.zeros(grid.shape, dtype=np.int8)
    np.add.at(arrivals, dst, 1)
    if forcing.arcs is not None:
        if forcing.subduction is None:
            raise ValueError("ocean arcs require subduction")
        resolve_pairs(grid, old, forcing, dst, arrivals, rank, best, sweep)
    keep = rank == best[dst]
    lost = ~keep
    gap = best == 2 * count
    births = int(gap.sum())
    removed = int(lost.sum())
    if births != removed:
        raise RuntimeError("unbalanced raster transport")

    if forcing.processes.underthrust:
        if forcing.collision != "structured":
            raise ValueError("underthrusting requires structured collision")
        old = layered(old)
    elif isinstance(old, LayeredWorld):
        raise ValueError("cannot drop the lower layer during transport")
    new = type(old)(old.step + 1, **{k: np.empty_like(v) for k, v in vars(old).items()
                                if k != "step"})
    if isinstance(new, LayeredWorld):
        for field in TRACKED:
            getattr(new, field).fill(0)
    if isinstance(new, MarginWorld):
        for field in margins.HEAT_FIELDS:
            getattr(new, field).fill(0)
        new.last_rupture.fill(0)
    if hasattr(new, "basement_m"):
        new.basement_m.fill(0)
    new.rift_damage.fill(0)
    closing, opening, contact = contacts(
        grid, old, forcing, dst, lost, gap, best, count)
    if forcing.raster_only:
        if forcing.subduction is not None:
            raise ValueError("subduction requires the normal-motion check")
        closing, opening = lost, gap
    repair = gap & ~opening
    if isinstance(old, LayeredWorld):
        initial_lower = float(old.buried_m.sum())
    old, split, breakup = fill_openings(grid, old, new, forcing, opening)
    new.birth_source[opening] = SPREADING
    new.birth_source[breakup] = BREAKUP
    new.birth_source[split] = STRETCHED
    # A raster hole without separation copies the local material and clock.
    # It is a new sample, never an age-zero ridge or a breakup event.
    if repair.any():
        new.carry_from(old, repair, repair, forcing.dt)
        new.crust_id[repair] = new.step * gap.size + forcing.site_id[repair]
        new.birth_source[repair] = REPAIR
        for key in ("crust_type", "thickness_m", "uplift_m", "extension", "seed_province"):
            getattr(new, key)[repair] = getattr(old, key)[repair]
        age = old.deformation_age[repair]
        new.deformation_age[repair] = age + forcing.dt * (age >= 0)
    survivors = tuple(a[keep] for a in src)
    targets = tuple(a[keep] for a in dst)
    new.carry_from(old, survivors, targets, forcing.dt)
    for previous, current in [(old.crust_type, new.crust_type),
                              (old.birth_source, new.birth_source),
                              (old.thickness_m, new.thickness_m),
                              (old.uplift_m, new.uplift_m),
                              (old.extension, new.extension),
                              (old.seed_province, new.seed_province)]:
        current[targets] = previous[survivors]
    age = old.deformation_age[survivors]
    new.deformation_age[targets] = age + forcing.dt * (age >= 0)

    if isinstance(new, LayeredWorld):
        for field in TRACKED:
            getattr(new, field)[targets] = getattr(old, field)[survivors]
    if isinstance(new, MarginWorld):
        for field in (*margins.HEAT_FIELDS, "last_rupture"):
            getattr(new, field)[targets] = getattr(old, field)[survivors]
        new.last_rupture[split & (new.margin_heat > 0)] = -1
    if hasattr(new, "basement_m"):
        new.basement_m[targets] = old.basement_m[survivors]
        new.basement_m[repair] = old.basement_m[repair]
    repair_volume = float(new.thickness_m[repair].sum())

    # Only a second continental arrival can displace a continental parcel.
    merged = closing & (old.crust_type == 1)
    load = np.zeros(grid.shape)
    np.add.at(load, tuple(a[merged] for a in dst), old.thickness_m[merged])
    extra = {}
    if isinstance(new, LayeredWorld):
        added, extra = emplace(old, new, forcing, merged, lost & ~closing, dst, load,
                               *_capacity(new, forcing.inheritance, forcing.processes.variable_capacity))
        _apply_gain(new, added)
    else:
        added = (_thicken(new, load, forcing.collision, forcing.inheritance)
                 if merged.any() else np.zeros_like(load))
    retained = float(added.sum())
    sub, arc = apply_subduction(grid, old, new, lost, closing, contact, forcing, arrivals, trace, sweep)

    if isinstance(new, MarginWorld):
        fraction = 1.
        if forcing.passive_only:
            quiet = margins.undisturbed(new, opening, load)
            fraction = _triangular_mean(quiet.astype(float), 1)
        margins.finish_step(new, breakup, added, forcing.dt, fraction)

    if trace is not None:
        # Indexed by source, so a three-way conflict records both losses.
        trace["loss_cause"] = np.select(
            [merged, sub, closing, lost], [1, 2, 3, 4], default=0).astype(np.uint8)
        if "first_breakup_step" not in trace:
            trace["first_breakup_step"] = np.zeros(grid.shape, dtype=int)
        first = trace["first_breakup_step"]
        first[breakup & (first == 0)] = new.step
        trace["boundary_type"] = boundary_types(
            new.plate_id, gap, repair, dst, lost, closing, merged, sub, arc)
        trace.update(arrivals=arrivals, collision_load_m=load, thickening_m=added,
                     repair=repair, opening=opening, converging_sources=closing,
                     stretched=split, breakup=breakup)
        for key, mask in (("gaps", gap), ("overlaps", arrivals > 1)):
            if key not in trace:
                trace[key] = np.zeros(grid.shape, dtype=np.int32)
            trace[key] += mask
    budget = {
        "step": new.step, "gaps": births, "created": births, "removed": removed,
        "overlap_cells": int((arrivals > 1).sum()),
        "merged_continental": int(merged.sum()),
        "discarded_oceanic": removed - int(merged.sum()),
        "created_thickness_m": float(new.thickness_m[opening & ~split].sum()) + repair_volume,
        "removed_thickness_m": float(old.thickness_m[lost].sum()),
        "redistributed_thickness_m": retained,
        "cap_loss_m": max(0.0, float(load.sum()) - retained),
    }
    if extra:
        budget.update(extra, cap_loss_m=0.)
        budget["storage_residual_m"] = (extra["lower_m"] - initial_lower
                                         + extra["lower_deleted_m"] - float(load.sum()) + retained)
        if abs(budget["storage_residual_m"]) > .001:
            raise RuntimeError("unbalanced underthrust transfer")
    if sweep is not None:
        requested = np.unique(sweep // count)
        budget.update(swept_columns=int(requested.size),
                      unfulfilled_columns=int(requested.size-sub.sum()),
                      unfulfilled_m=float(old.thickness_m.ravel()[requested].sum()
                                          - old.thickness_m[sub].sum()))
    if forcing.extension:
        budget.update(continental_splits=int(split.sum()), breakup_cells=int(breakup.sum()),
                      ocean_births=int((opening & ~split).sum()))
    if not forcing.raster_only:
        for name, mask in [("subducted", sub), ("numerical_removals", lost & ~closing),
                           ("unsupported", closing & ~merged & ~sub),
                           ("collision", merged)]:
            budget[name] = int(mask.sum())
            budget[name + "_thickness_m"] = float(old.thickness_m[mask].sum())
        budget.update(numerical_fills=int(repair.sum()),
                      repair_thickness_m=repair_volume,
                      spreading_births=int((opening & ~split & ~breakup).sum()),
                      discarded_oceanic=int((lost & ~sub & (old.crust_type == 0)).sum()))
        if forcing.arcs is not None:
            # A subset of subducted, never a second withdrawal.
            budget.update(ocean_ocean=int(arc.sum()),
                          ocean_ocean_thickness_m=float(old.thickness_m[arc].sum()))
    return new, budget


def controlled_rift(grid, axis_x=0):
    """An intact continental strip with a distant oceanic removal zone."""
    z, x = np.indices(grid.shape)
    offset, _ = grid.displacement(x - axis_x, z)
    plate = (offset >= 0).astype(np.int16)
    land = np.abs(offset) < grid.nx / 4
    ids = z * grid.nx + x
    thickness = np.where(land, 38_000.0 + 1000 * np.cos(2*np.pi*z/grid.nz), 7000.)
    state = World(0, plate, ids, np.where(land, 250, 100), land.astype(np.uint8),
                  thickness, np.zeros(grid.shape), land.astype(np.uint8),
                  np.full(grid.shape, -1), np.zeros(grid.shape))
    return state, Forcing(np.array([[-1, 0], [1, 0]]), np.full(grid.shape, 7000.), ids)


def controlled_arc(grid, seed=42, direction=1):
    """Old ocean advances across x=0 under stationary younger ocean."""
    z, x = np.indices(grid.shape)
    upper = (direction*x) % grid.nx < grid.nx // 2
    ids = z * grid.nx + x
    rock = np.full(grid.shape, 7000.)
    state = World(0, upper.astype(np.int16), ids, np.where(upper, 70, 130),
                  np.zeros(grid.shape, np.uint8), rock, np.zeros(grid.shape),
                  np.zeros(grid.shape, np.uint8), np.full(grid.shape, -1), np.zeros(grid.shape))
    return state, Forcing(np.array([[direction, 0], [0, 0]]), rock.copy(), ids,
                          subduction=Subduction(), arcs=arc_forcing(grid, state, 2, seed))


def simulate(grid, seed, steps, config=None, trace=None, case="tectonics", births=None, history=None, *,
             processes=Processes(), turn_period=epochs.PERIOD):
    if case != "tectonics" and processes != Processes():
        raise ValueError("experimental processes require the tectonics case")
    if config is None:
        config = Config(ocean_arcs=case == "ocean-arc")
    if config.reorganize and (case != "tectonics" or config.raster_only or not config.extension):
        raise ValueError("epochs require tectonics with extension and normal motion checks")
    if case == "tectonics":
        world, forcing = initialize(grid, seed, config, processes=processes)
    elif case == "ocean-arc":
        world, forcing = controlled_arc(grid, seed)
        forcing = replace(forcing, subduction=config.subduction or Subduction(),
                          arcs=forcing.arcs if config.ocean_arcs else None)
    else:
        world, forcing = controlled_rift(grid, grid.nx // 2)
    frames = {"start": world}
    budgets = []
    events = []
    if history is not None:
        history.update(events=events, epoch_steps=epochs.PERIOD if config.reorganize else None,
                       turn_period=turn_period if config.reorganize else None)
        epochs.record(history, world, forcing.velocity_xz)
    for step in range(1, steps + 1):
        motion = forcing
        if case == "rift-limited" and step > 2:
            motion = replace(forcing, velocity_xz=np.zeros_like(forcing.velocity_xz))
        previous = world
        world, budget = advance(grid, previous, motion, trace)
        if births is not None:
            # Record even parcels that disappear between saved snapshots.
            z, x = np.where(world.birth_step == step)
            births.append(dict(x=x, z=z, birth_step=np.full(x.shape, step),
                               birth_source=world.birth_source[z, x], crust_id=world.crust_id[z, x],
                               crust_type=world.crust_type[z, x], plate_id=world.plate_id[z, x]))
        if config.reorganize:
            forcing = epochs.reorganize(grid, previous, world, forcing, seed, events, turn_period)
        if history is not None:
            epochs.record(history, world, forcing.velocity_xz)
        budgets.append(budget)
        if step == steps // 2:
            frames["middle"] = world
    frames["end"] = world
    return frames, forcing, budgets
