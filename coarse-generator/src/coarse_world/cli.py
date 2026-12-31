"""Run the periodic surface, controlled spreading or multi-plate experiment."""

import argparse
import json
from dataclasses import asdict
from math import isfinite
from pathlib import Path

import numpy as np

from .boundaries import BOUNDARIES, MIN_NORMAL, SOURCES
from .continents import PROVINCES
from .diagnostics import audit
from .epochs import PERIOD, paths
from .shortening import Processes
from .export import write_fields, write_metadata
from .extension import BREAK_STRAIN, BREAK_THICKNESS_M
from .grid import Grid
from .render import render_spreading, render_surface, render_world
from .spreading import snapshots
from .subduction import Subduction
from .surface import test_surface
from .tectonics import Config, simulate
from .water import calibrate, marine_mask, ocean_draw


def run(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("surface", "spreading", "tectonics",
                                           "rift-limited", "rift-sustained", "ocean-arc"), default="surface")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--nx", type=int, default=Grid.nx, help="width in cells")
    parser.add_argument("--nz", type=int, default=Grid.nz, help="height in cells")
    parser.add_argument("--cell-blocks", type=float, default=Grid.cell_blocks)
    datum = parser.add_mutually_exclusive_group()
    datum.add_argument("--sea-level", type=float, default=0, help="meters")
    datum.add_argument("--ocean-target", nargs="*", type=float,
                       help="calibrate initial marine area, optionally give triangular min mode max")
    parser.add_argument("--steps", type=int, help="default 64 spreading, 24 tectonics, 6 rift or arc")
    parser.add_argument("--layout", choices=("legacy", "assemblies", "hierarchy"), default="hierarchy")
    parser.add_argument("--no-inheritance", action="store_true", help="uniform compliance")
    parser.add_argument("--no-extension", action="store_true", help="replay immediate gap births")
    parser.add_argument("--raster-only", action="store_true", help="replay pre-gate-6 transport")
    parser.add_argument("--subduction", choices=("off", "on"), help="defaults on for the arc control only")
    parser.add_argument("--ocean-arcs", choices=("off", "on"), help="defaults on for the arc control only")
    parser.add_argument("--epochs", action="store_true", help="seeded six-step motion and plate failure")
    parser.add_argument("--turn-period", type=int, default=PERIOD,
                        help="time between scheduled turns, damage checks remain every six steps")
    parser.add_argument("--underthrust", action="store_true", help="track unplaced shortening in an advected lower layer")
    parser.add_argument("--distributed-rift", action="store_true", help="spread early rift strain before localization")
    parser.add_argument("--tapered-rift", action="store_true", help="taper localized donor weights")
    parser.add_argument("--evolving-supply", action="store_true", help="time-varying ridge supply at fixed sites")
    parser.add_argument("--core-offset", type=float, default=0., help="initial continental score offset")
    parser.add_argument("--shortening-sigma", type=float, default=8., help="underthrust transfer width, cells")
    parser.add_argument("--mobile-axis", action="store_true", help="allocate spreading births by translated plate support")
    parser.add_argument("--variable-capacity", action="store_true", help="vary shortening limit with pre-gain thickness")
    parser.add_argument("--varied-shapes", action="store_true", help="bend and elongate starting assemblies")
    parser.add_argument("--face-relief", action="store_true", help="drive relief from closing shared faces")
    for field, default in vars(Subduction()).items():
        parser.add_argument("--" + field.replace("_", "-"), type=float, default=default,
                            help="meters for amplitudes, cells for offsets and widths")
    parser.add_argument("--assemblies", type=int, default=5)
    parser.add_argument("--fragments", type=int, default=10)
    parser.add_argument("--collision", choices=("legacy", "structured", "limited-support"), default="structured")
    parser.add_argument("--out", type=Path, help="default ../runs/<case>")
    args = parser.parse_args(argv)
    try:
        grid = Grid(args.nx, args.nz, args.cell_blocks)
    except ValueError as error:
        parser.error(str(error))
    if args.seed < 0 or not isfinite(args.sea_level):
        parser.error("use a nonnegative seed and finite sea level")
    try:
        processes = Processes(**{k:getattr(args,k) for k in vars(Processes())})
    except ValueError as error:
        parser.error(str(error))
    if processes != Processes() and args.case != "tectonics":
        parser.error("experimental processes require --case tectonics")
    if args.turn_period < PERIOD or args.turn_period % PERIOD or (args.turn_period != PERIOD and not args.epochs):
        parser.error("--turn-period needs --epochs and a positive multiple of six")
    if args.underthrust and args.collision != "structured":
        parser.error("--underthrust requires structured collision")
    if args.variable_capacity and not args.underthrust:
        parser.error("--variable-capacity requires --underthrust")
    if args.varied_shapes and args.layout == "legacy":
        parser.error("--varied-shapes requires an assembly layout")
    if not args.underthrust and args.shortening_sigma != 8:
        parser.error("--shortening-sigma requires --underthrust")
    if args.no_extension and (args.tapered_rift or args.distributed_rift):
        parser.error("rift options require extension")
    control = args.case.startswith("rift-")
    target = None
    if args.ocean_target is not None:
        if args.case != "tectonics":
            parser.error("--ocean-target applies to tectonics only")
        triangle = args.ocean_target or [.60, .70, .80]
        try:
            target = ocean_draw(args.seed, triangle)
        except ValueError as error:
            parser.error(str(error))
    if args.epochs and (args.case != "tectonics" or args.raster_only or args.no_extension):
        parser.error("--epochs requires tectonics with extension and normal motion checks")
    arc_control = args.case == "ocean-arc"
    default = "on" if arc_control else "off"
    arcs = (args.ocean_arcs or default) == "on"
    settings = None
    if (args.subduction or default) == "on":
        if args.case not in ("tectonics", "ocean-arc") or args.raster_only:
            parser.error("subduction requires tectonics with normal-motion checks")
        try:
            settings = Subduction(**{k: getattr(args, k) for k in vars(Subduction())})
        except ValueError as error:
            parser.error(str(error))
    elif arcs or arc_control:
        parser.error("ocean arcs require --subduction on")
    if args.face_relief and (settings is None or args.case != "tectonics"):
        parser.error("--face-relief requires tectonics with --subduction on")
    if args.steps is None:
        args.steps = 6 if control or arc_control else (24 if args.case == "tectonics" else 64)
    if arc_control and (grid.nx < 64 or grid.nz < 32 or not 2 <= args.steps < grid.nx / 4):
        parser.error("arc control needs nx >= 64, nz >= 32 and 2 <= steps < nx / 4")
    if control and (args.no_extension or args.steps < 4 or args.steps >= grid.nx / 4):
        parser.error("rift controls require extension and 4 <= steps < nx / 4")
    if args.case == "spreading" and (args.steps < 2 or grid.nx < 4):
        parser.error("spreading needs at least two steps and four columns")
    if args.case == "tectonics" and (args.steps < 2 or min(grid.shape) < 4):
        parser.error("tectonics needs at least two steps and four cells per axis")
    if args.assemblies < 1 or args.fragments < 0:
        parser.error("use at least one assembly and a nonnegative fragment count")

    out = args.out or Path("../runs") / args.case
    out.mkdir(parents=True, exist_ok=True)
    if args.case == "surface":
        elevation = test_surface(grid, args.seed)
        write_fields(out / "surface.npz", elevation, args.sea_level)
        write_metadata(out, grid, args.seed, args.sea_level, case=args.case)
        render_surface(out, grid, elevation, args.sea_level)
    elif args.case == "spreading":
        ridge_x = grid.nx // 3
        frames = snapshots(grid, args.seed, args.steps, ridge_x)
        elevations = {name: state.elevation() for name, state in frames.items()}
        for name, state in frames.items():
            write_fields(
                out / f"{name}.npz", elevations[name], args.sea_level,
                plate_id=state.plate_id, crust_id=state.crust_id, age_steps=state.age_steps,
                buoyancy_m=state.buoyancy_m,
            )
        write_metadata(
            out, grid, args.seed, args.sea_level, case=args.case,
            steps=args.steps, snapshots={k: v.step for k, v in frames.items()},
            ridge_before_x_by_row_at_start=(ridge_x + frames["start"].ridge.offset_x).tolist(),
            ridge_drift_z_per_step=1, sink_offset_x=grid.nx // 2,
            source_period_steps=grid.nx,
            plate_velocity_cells_per_step_xz={"1": [-1, 1], "2": [1, 1]},
            created_per_step=2 * grid.nz, removed_per_step=2 * grid.nz,
            crust_type="oceanic", elevation_scale_m=[-5400, -1600],
        )
        render_spreading(out, grid, frames, elevations)
    else:
        config = Config(args.layout, args.assemblies, args.fragments, args.collision,
                        not args.no_inheritance, not args.no_extension, args.raster_only, settings, arcs,
                        args.epochs, args.face_relief)
        trace = {}
        births = []
        history = {} if args.case == "tectonics" else None
        frames, forcing, budgets = simulate(grid, args.seed, args.steps, config, trace, args.case,
                                            births=births, history=history, processes=processes,
                                            turn_period=args.turn_period)
        trajectories = None
        if history is not None:
            (out / "lifecycle.json").write_text(json.dumps(history, indent=2) + "\n")
            trajectories = paths(history)
        np.savez_compressed(out / "births.npz", **{
            key: np.concatenate([row[key] for row in births]) for key in births[0]
        })
        elevations = {name: state.elevation() for name, state in frames.items()}
        metrics = {}
        if target is not None:
            args.sea_level = calibrate(elevations["start"], target)
        for name, state in frames.items():
            layers = dict(vars(state), province=state.province, new_ocean=state.new_ocean,
                          birth_step=state.birth_step)
            del layers["step"]
            write_fields(out / f"{name}.npz", elevations[name], args.sea_level, **layers)
            metrics[name] = audit(dict(layers, elevation_m=elevations[name]),
                                  args.sea_level, state.step, forcing.velocity_xz, trajectories)
            if target is not None:
                metrics[name]["marine_fraction"] = float(marine_mask(elevations[name], args.sea_level).mean())
        np.savez_compressed(out / "boundary.npz", **trace)
        write_metadata(
            out, grid, args.seed, args.sea_level, case=args.case, steps=args.steps,
            snapshots={k: v.step for k, v in frames.items()},
            plate_velocity_cells_per_step_xz=(history["states"][0]["velocity_xz"] if history
                                               else forcing.velocity_xz.tolist()),
            lifecycle="lifecycle.json" if history else None,
            ocean_target=None if target is None else dict(triangle=triangle, initial_target=target),
            crust_type={"0": "oceanic", "1": "continental"},
            elevation_scale_m=[args.sea_level - 6000, args.sea_level + 6000],
            budgets=budgets, config=asdict(config), metrics=metrics,
            processes=asdict(processes), turn_period=args.turn_period if args.epochs else None,
            arc_polarity=None if forcing.arcs is None else dict(
                initial_mean_ocean_age=forcing.arcs.mean_age.tolist(),
                offset_cells=forcing.arcs.offset, width_cells=forcing.arcs.width,
                downgoing="higher mean age, then higher plate ID"),
            birth_sources=SOURCES, boundary_types=BOUNDARIES, minimum_normal_speed=MIN_NORMAL,
            opening_steps=2 if args.case == "rift-limited" else args.steps,
            breakup_min_log_stretch=BREAK_STRAIN, breakup_max_thickness_m=BREAK_THICKNESS_M,
            province_labels=PROVINCES, land_connectivity=8,
            deformation_age_units="steps since significant deformation, -1 if unknown",
        )
        render_world(out, grid, frames, elevations, args.sea_level, trace)
    print(out.resolve())
