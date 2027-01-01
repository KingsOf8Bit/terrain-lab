"""Generate a long-horizon world and render its final checkpoint."""
import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from . import epochs, margins, resolution, tectonics
from .export import write_fields, write_metadata
from .horizon import ledger, write_rows
from .resistance import respond
from .shortening import Processes
from .subduction import Subduction


def account(old, state, trace, b, initial, deleted):
    ledger(old, state, trace, b)
    loss = trace["loss_cause"] == 4
    ocean = old.thickness_m[loss & (old.crust_type == 0)].sum()
    repair = state.thickness_m[trace["repair"] & (state.crust_type == 0)].sum()
    active = (state.thickness_m * state.crust_type).sum()
    total = state.thickness_m.sum() + b["lower_m"]
    residual = (total - old.thickness_m.sum() - old.buried_m.sum()
                - b["created_thickness_m"] + b["subducted_thickness_m"]
                + b["unsupported_thickness_m"] + b["numerical_removals_thickness_m"]
                + b["lower_deleted_m"] + b["cap_loss_m"])
    original = state.original_m + state.buried_original_m
    deleted += b["original_deleted_m"]
    assert abs(residual) < .001 and abs(original.sum() + deleted - initial) < .001
    assert (state.original_m <= state.thickness_m + .001).all()
    assert (state.buried_original_m <= state.buried_m + .001).all()
    assert not original[state.crust_type == 0].any()
    b.update(numerical_ocean_m=ocean, numerical_continent_m=b["numerical_removals_thickness_m"]-ocean,
             repair_ocean_m=repair, repair_continent_m=b["repair_thickness_m"]-repair,
             active_m=active, total_m=total, combined_residual=residual,
             original_m=original.sum(), original_residual=original.sum()+deleted-initial,
             copy_m=active+b["lower_m"]-original.sum(), max_lower_m=state.buried_m.max())
    return deleted


def run(args):
    start = perf_counter()
    grid, native, scale = resolution.grids(args.nx, args.nz, args.fixed_extent)
    schedule = resolution.schedule(args, grid, scale) if args.motion_history else None
    folder = args.out
    folder.mkdir(parents=True)
    subduction = Subduction(trench_offset=3*scale, trench_width=1.5*scale,
                            belt_offset=10*scale, belt_width=4*scale)
    cfg = tectonics.Config(subduction=subduction, ocean_arcs=True, reorganize=True)
    # M12 footprint comparison datum, fixed before any variants run.
    reference, _ = tectonics.initialize(grid, args.seed, cfg)
    level = float(np.quantile(reference.elevation(), .70))
    opts = Processes(shortening_sigma=8*scale, underthrust=True, distributed_rift=True,
                     core_offset=args.offset, mobile_axis=args.axis, evolving_supply=args.supply,
                     tapered_rift=args.taper,
                     variable_capacity=args.capacity, varied_shapes=args.shapes)
    origins = {}
    state, drive = tectonics.initialize(grid, args.seed, cfg, processes=opts, clustered=args.cluster,
                                        blocks=args.blocks, weighted_plates=args.weighted_plates,
                                        labels=origins)
    if args.curved_fronts or args.setback or args.arc_centres is not None:
        from .fronts import configure
        drive = replace(drive, arcs=configure(grid, drive.arcs, args.seed,
                                              args.curved_fronts, args.arc_centres, args.setback))
    if args.mainland_arcs or args.bank_spread:
        drive = replace(drive, arcs=replace(drive.arcs, mainland=args.mainland_arcs,
                                             bank_spread=args.bank_spread))
    if args.margins:
        state = tectonics.with_margins(state)
        drive = replace(drive, passive_only=args.passive_only)
    snapshots = sorted(t for t in {0, 1, 4, 8, 12, 24, 96, args.steps} if t <= args.steps)
    hist = dict(settings=asdict(cfg), options=asdict(opts), args=vars(args), datum=level,
                events=[], pitch=native.cell_blocks, scale=scale, turn=24, dt=1, snapshots=snapshots)
    if args.basement:
        from . import basement
        basement_params = basement.Parameters(
            regional=args.basement!="local", platform_m=220. if args.basement=="platform" else -320.)
        state = basement.initialize(grid, state, args.seed, basement_params)
        hist["basement_model"] = asdict(basement_params)
    massifs = None
    if args.massifs:
        from .massifs import Massifs, Parameters
        massifs = Massifs(grid, args.seed, Parameters(strength=args.massifs))
        hist["massif_model"] = asdict(massifs.p)
    if scale != 1:
        state, drive = resolution.refine(native, scale, state, drive, origins, massifs)
        grid = native
    channels = round(args.channel_cells*scale**2)
    surface = None
    if args.surface or args.drainage:
        from . import drainage, fluvial
        hist["lake_loss"] = drainage.LOSS
        if args.surface:
            params = fluvial.Parameters.suspended() if args.suspended else fluvial.Parameters()
            if args.creep:
                params = replace(params, diffusivity=54_000.)
            params = replace(params, plume_steps=round(params.plume_steps*scale**2),
                             major_cells=round(params.major_cells*scale**2),
                             folds=args.folds, subsidence=args.subsidence,
                             platform_trap=bool(args.platform_trap), graded_reserve=args.platform_trap=="graded",
                             area_settling=args.area_settling,
                             facets=args.facets, channel_cells=channels,
                             valley_width=args.valley_width, shelf_settling=args.shelf_settling)
            surface = fluvial.History(grid, level, state.elevation(), params, massifs=massifs,
                                      arc_build_time=args.arc_build_time)
            hist["surface_model"] = asdict(surface.p)
    if args.margins:
        hist["margin_model"] = dict(amplitude_m=margins.AMPLITUDE_M, cooling=margins.COOLING_TIME,
                                     reach_cells=margins.REACH, min_heat=margins.MIN_HEAT,
                                     response_time=margins.RESPONSE_TIME)
    (folder/"config.json").write_text(json.dumps(hist, indent=2, default=str))
    write_metadata(folder, grid, args.seed, level, steps=args.steps, margins=args.margins)
    rows = []
    initial = state.original_m.sum()
    deleted = 0.
    tectonic_s = diagnostic_s = 0.
    for t in range(args.steps+1):
        start_step = perf_counter()
        if t:
            old, tr, applied = state, {}, motion
            state, b = tectonics.advance(grid, old, motion, tr)
            deleted = account(old, state, tr, b, initial, deleted)
            # Advect damage by the actual motion. Preserve the external
            # compass schedule (including its own endogenous daughters).
            if schedule is None:
                drive = epochs.reorganize(grid, old, state, drive, args.seed, hist["events"], 24,
                                          realized=motion.velocity_xz, sustained=args.traction)
            rows.append(b)
        if schedule is None:
            motion = respond(grid, state, drive, args.drag/scale, args.rate*scale)
            command = drive.velocity_xz
        else:
            velocities, shifts = schedule
            command = velocities[t]
            motion = replace(drive, velocity_xz=shifts[t], command_xz=command)
        epochs.record(hist, state, motion.velocity_xz)
        hist["states"][-1]["drive"] = command.tolist()
        tectonic_s += perf_counter()-start_step
        if t and surface:
            surface.advance(old, state, applied, tr, args.surface_substeps)
        if t in snapshots:
            e = surface.height if surface else state.elevation()
            layers = {k:v for k,v in vars(state).items() if k != "step"}
            if not t:
                layers.update(origins)
            if args.arc_build_time is not None:
                layers["arc_target_m"] = layers.pop("arc_m")
                if surface.volcanism.rows:
                    write_rows(folder/"volcanism.csv", surface.volcanism.rows)
            if massifs:
                rock = state.elevation(include_arc=args.arc_build_time is None)
                layers["reference_m"] = rock
                layers["massif_m"] = massifs.relief(state, rock, level)
                if not surface:
                    e = rock + layers["massif_m"]
            if surface:
                layers.update(surface.fields())
                if surface.rows:
                    write_rows(folder/"surface.csv", surface.rows)
            if args.drainage:
                before = perf_counter()
                seeds = drainage.ocean_seed(surface.base if surface else e, level)
                layers.update(drainage.route(e, level, seeds, facets=args.facets,
                                             channel_cells=channels))
                if surface and t:
                    layers.update(surface.interval_fields())
                diagnostic_s += perf_counter()-before
            hist.update(tectonic_s=tectonic_s, diagnostic_routing_s=diagnostic_s)
            if t:
                layers.update({k:tr[k] for k in ("thickening_m", "boundary_type", "breakup",
                                                  "stretched", "repair", "collision_load_m")})
            if args.margins:
                layers["margin_support_m"] = state.margin_support()
            if args.basement:
                layers["basement_support_m"] = state.basement_support()
            file = folder/f"t{t}.npz"
            write_fields(file, e, level, **layers)
            with np.load(file) as data:
                np.testing.assert_array_equal(data["elevation_m"], e)
                np.testing.assert_array_equal(data["depth_m"], np.maximum(0, level-e))
            if rows:
                write_rows(folder/"budget.csv", rows)
            hist["runtime_s"] = perf_counter()-start
            (folder/"history.json").write_text(json.dumps(hist, default=str))
            print(folder, t, round(hist["runtime_s"], 2), (e>level).mean(), state.crust_type.mean(), flush=True)


    from .render import clean_map
    clean_map(e, level, folder / f"t{args.steps}.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--nx", type=int, default=512)
    parser.add_argument("--nz", type=int, default=512)
    parser.add_argument("--fixed-extent", action="store_true",
                        help="keep 1,335,840 blocks across x and sample the 512-wide start")
    parser.add_argument("--motion-history", type=Path,
                        help="replay translations from a split-free reference history.json")
    parser.add_argument("--steps", type=int, default=192)
    parser.add_argument("--drag", type=float, default=.06)
    parser.add_argument("--rate", type=float, default=1.)
    parser.add_argument("--offset", type=float, default=.65)
    for flag in ("axis", "supply", "capacity", "shapes", "cluster", "taper"):
        parser.add_argument("--" + flag, action="store_true")
    parser.add_argument("--blocks", action="store_true",
                        help="assemble shields, elongated terranes and fragment chains")
    parser.add_argument("--weighted-plates", action="store_true",
                        help="use unequal periodic power cells for the starting plates")
    parser.add_argument("--facets", action="store_true",
                        help="share water and sediment between adjacent downhill directions")
    parser.add_argument("--channel-cells", type=int, default=0,
                        help="confine facet flow above this drainage area in cells (0 disables)")
    parser.add_argument("--valley-width", action="store_true",
                        help="spread stream power over a cell-scale valley footprint")
    parser.add_argument("--massifs", nargs="?", type=float, default=0., const=1., metavar="FRACTION",
                        help="redistribute highland shortening support (0 to 1, flag alone uses 1)")
    parser.add_argument("--basement", nargs="?", const="local", choices=("local","regional","platform"),
                        help="carry inherited shield and basin buoyancy on continental crust")
    parser.add_argument("--margins", action="store_true",
                        help="enable experimental cooling of stretched continental margins")
    parser.add_argument("--drainage", action="store_true",
                        help="export frozen drainage on each saved elevation")
    parser.add_argument("--surface", action="store_true",
                        help="evolve erosion and sediment with internal runoff routing")
    parser.add_argument("--arc-build-time", type=float, metavar="STEPS",
                        help="replace transient ocean arcs with construction over this e-folding time")
    fronts = parser.add_mutually_exclusive_group()
    fronts.add_argument("--curved-fronts", action="store_true",
                        help="fit and displace trench and volcanic front together")
    fronts.add_argument("--setback", action="store_true",
                        help="use the offshore variant of the curved fronts")
    parser.add_argument("--arc-centres", type=float, nargs="?", const=.28, metavar="THRESHOLD",
                        help="concentrate oceanic construction on receptive crust")
    parser.add_argument("--mainland-arcs", action="store_true", help="build continental volcanic centres")
    parser.add_argument("--bank-spread", action="store_true", help="spread steep oceanic emplacement targets")
    parser.add_argument("--folds", action="store_true", help="carry folded layers with shortened crust")
    parser.add_argument("--subsidence", action="store_true", help="allow margin and foreland flexure")
    parser.add_argument("--platform-trap", nargs="?", const="fixed", choices=("fixed","graded"),
                        help="reserve water depth and capture plume sediment in subsiding water")
    parser.add_argument("--shelf-settling", action="store_true",
                        help="allow offshore sediment to settle on submerged platforms")
    parser.add_argument("--suspended", action="store_true",
                        help="couple local erosion and settling with longer transport")
    parser.add_argument("--area-settling", action="store_true",
                        help="spread lake deposits over wetted area up to local capacity")
    parser.add_argument("--creep", action="store_true",
                        help="add conservative hillslope transport")
    parser.add_argument("--surface-substeps", type=int, default=1,
                        help="equal surface intervals per tectonic step")
    parser.add_argument("--passive-only", action="store_true",
                        help="limit the margin response to undisturbed plate interiors")
    parser.add_argument("--traction", action=argparse.BooleanOptionalAction, default=True,
                        help="use sustained drive for damage while advecting by actual motion")
    args = parser.parse_args()
    if (args.folds or args.subsidence) and not args.surface:
        parser.error("--folds and --subsidence require --surface")
    if args.platform_trap and not args.subsidence:
        parser.error("--platform-trap requires --subsidence")
    if args.mainland_arcs and args.arc_centres is None:
        parser.error("--mainland-arcs requires --arc-centres")
    if args.bank_spread and args.arc_build_time is None:
        parser.error("--bank-spread requires --arc-build-time")
    if args.shelf_settling and not args.surface:
        parser.error("--shelf-settling requires --surface")
    if args.arc_centres is not None and (args.arc_build_time is None or not np.isfinite(args.arc_centres)):
        parser.error("--arc-centres requires a finite threshold and --arc-build-time")
    if args.arc_build_time is not None:
        if not args.surface or not np.isfinite(args.arc_build_time) or args.arc_build_time <= 0:
            parser.error("--arc-build-time requires --surface and a finite positive time")
    if not 0 <= args.massifs <= 1:
        parser.error("--massifs accepts a fraction in [0, 1]")
    if args.valley_width and not args.surface:
        parser.error("--valley-width requires --surface")
    if (args.creep or args.suspended or args.area_settling) and not args.surface:
        parser.error("--creep, --suspended and --area-settling require --surface")
    if args.channel_cells and (not args.facets or args.channel_cells < 2):
        parser.error("--channel-cells requires --facets and a value of at least 2")
    if args.facets and not (args.surface or args.drainage):
        parser.error("--facets requires --surface or --drainage")
    if args.surface_substeps < 1:
        parser.error("surface substeps must be positive")
    if args.passive_only and not args.margins:
        parser.error("--passive-only requires --margins")
    if args.steps < 0 or args.seed < 0:
        parser.error("seed and steps must be nonnegative")
    if not (0 < args.rate <= 1 and np.isfinite(args.drag) and args.drag >= 0):
        parser.error("expected rate in (0, 1] and finite nonnegative drag")
    run(args)


if __name__ == "__main__":
    main()
