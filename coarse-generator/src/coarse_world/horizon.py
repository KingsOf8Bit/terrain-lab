"""Instrument the existing transport loop. Run via python -m coarse_world.horizon."""
import argparse
import csv
from dataclasses import asdict
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from . import epochs
from .grid import Grid
from .subduction import Subduction
from .tectonics import Config, advance, initialize

CAUSES = ("survived", "collision", "subducted", "unsupported", "numerical_removals")


def write_rows(file, rows):
    with file.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sample(world):
    return dict(**{k:v for k,v in vars(world).items() if k != "step"},
                elevation_m=world.elevation(), birth_step=world.birth_step)


class Tracers:
    """Stratify by starting plate. No replacement of lost IDs."""
    def __init__(self, grid, world, seed):
        self.grid = grid
        rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(10,)))
        sites = [np.flatnonzero(world.plate_id == p) for p in np.unique(world.plate_id)]
        ids = np.concatenate([rng.choice(a, min(len(a), 128), replace=False) for a in sites])
        self.ids = world.crust_id.ravel()[ids]
        self.position = np.column_stack((ids % grid.nx, ids // grid.nx))
        self.origin = self.position.copy()
        self.command = np.zeros_like(self.position, dtype=float)
        self.travel = np.zeros(len(ids))
        self.alive = np.ones(len(ids), bool)
        self.rows = []
        self.save(world, np.zeros(len(ids), dtype=int))

    def save(self, state, cause):
        i = np.flatnonzero(self.alive)
        x,z = self.position[i].T
        src = self.grid.index(x,z)
        fields = ("plate_id","age_steps","crust_type","thickness_m","seed_province",
                  "deformation_age","uplift_m","extension","belt_m","arc_m","trench_m")
        # At a loss, position, age and path stop at the last observed site.
        self.rows.append(np.column_stack([np.full(len(i),state.step), self.ids[i], x,z,
                      self.command[i], self.travel[i], cause[i],
                      *(getattr(state,k)[src] for k in fields)]))

    def advance(self, old, new, v, loss):
        i = np.flatnonzero(self.alive)
        site = self.grid.index(*self.position[i].T)
        cause = np.zeros(len(self.ids), int)
        cause[i] = loss[site]
        self.command[i] += v[old.plate_id[site]]
        self.alive[cause>0] = False
        i = np.flatnonzero(self.alive)
        # Find IDs in the realized raster independently of their commands.
        inverse = np.full(new.plate_id.size, -1)
        ids = new.crust_id.ravel()
        initial = ids < len(inverse)
        inverse[ids[initial]] = np.flatnonzero(initial)
        sites = inverse[self.ids[i]]
        assert (sites >= 0).all()
        dx,dz = self.grid.displacement(sites%self.grid.nx-self.position[i,0],
                                       sites//self.grid.nx-self.position[i,1])
        self.position[i] += np.column_stack((dx,dz)).astype(int)
        self.travel[i] += np.hypot(dx,dz)
        np.testing.assert_array_equal(self.position[i]-self.origin[i], self.command[i])
        self.save(new, cause)
        # Append terminal records with last observed material, attempted
        # command, and the time of loss. Never read the winning parcel.
        alive = self.alive
        self.alive = cause>0
        self.save(old, cause)
        self.rows[-1][:,0] = new.step
        self.alive = alive

    def export(self, folder):
        np.savez_compressed(folder/"tracers.npz", rows=np.concatenate(self.rows),
            columns="step id x z command_x command_z travel loss plate age type thickness province deformation_age uplift extension belt arc trench".split())


def ledger(old, state, trace, b):
    loss = trace["loss_cause"]
    b["ocean_created_m"] = b["created_thickness_m"]-b["repair_thickness_m"]
    b["sum_thickness_m"] = float(state.thickness_m.sum())
    b["residual_m"] = (b["sum_thickness_m"] - old.thickness_m.sum()
                       - b["created_thickness_m"] + b["removed_thickness_m"]
                       - b["redistributed_thickness_m"])
    b["continental_cells"] = int(state.crust_type.sum())
    b["repair_continental"] = int(state.crust_type[trace["repair"]].sum())
    b["numerical_continental_loss"] = int(old.crust_type[loss==4].sum())
    b["cap_cells"] = int((state.thickness_m>=65000).sum())
    gain = state.uplift_m/.14
    b["relative_cap_cells"] = int((abs(.55*(state.thickness_m-gain)-gain)<1).sum())
    assert b["created"] == b["removed"] == sum(b[k] for k in CAUSES[1:])
    assert b["created"] == b["continental_splits"]+b["ocean_births"]+b["numerical_fills"]
    assert abs(b["residual_m"]) < .001
    assert b["continental_cells"] == (int(old.crust_type.sum()) + b["continental_splits"]
            + b["repair_continental"] - b["numerical_continental_loss"] - b["collision"])


def run(seed, mode, plan, out):
    start = perf_counter()
    grid = Grid(*plan["grid"])
    duration = plan["checkpoints"][-1] if (mode=="sustained" or seed in plan["long_"+mode]) else plan["short_duration"]
    period = 24 if mode=="sustained" else plan["turn_period"]
    config = Config(subduction=Subduction(), ocean_arcs=True, reorganize=mode!="fixed")
    folder = out/mode/f"seed-{seed}"
    folder.mkdir(exist_ok=True, parents=True)
    state, motion = initialize(grid,seed,config)
    history = dict(events=[], seed=seed, mode=mode, settings=asdict(config),
                   turn_period=period if config.reorganize else None, dt=1, duration=duration,
                   damage_period=epochs.PERIOD, causes=CAUSES)
    epochs.record(history,state,motion.velocity_xz)
    tracers = Tracers(grid,state,seed)
    budgets, losses, births, boundaries = [], [], [], []
    np.savez_compressed(folder/"t0.npz", **sample(state))
    for t in range(1,duration+1):
        prev = state
        trace = {}
        v = motion.velocity_xz
        state,b = advance(grid,prev,motion,trace)
        ledger(prev,state,trace,b)
        budgets.append(b)
        loss = trace["loss_cause"]
        lost = loss>0
        losses.append(np.column_stack((prev.crust_id[lost], np.flatnonzero(lost),
             prev.plate_id[lost], loss[lost], prev.crust_type[lost], prev.birth_source[lost],
             np.full(b["removed"],t))).astype(np.int32))
        gap = trace["arrivals"]==0
        births.append(np.column_stack((state.crust_id[gap], state.plate_id[gap],
                       state.birth_source[gap], state.crust_type[gap])).astype(np.int32))
        boundaries.append(trace["boundary_type"])
        # Check all trajectories up to the last interval before loss.
        z,x = np.indices(grid.shape)
        dx,dz = np.moveaxis(v[prev.plate_id],-1,0)
        arrived = state.crust_id[grid.index(x+dx,z+dz)] == prev.crust_id
        assert np.array_equal(arrived, ~lost)
        if config.reorganize:
            motion = epochs.reorganize(grid,prev,state,motion,seed,history["events"],period)
        epochs.record(history,state,motion.velocity_xz)
        row = history["states"][-1]
        row["boundaries"] = np.bincount(trace["boundary_type"].ravel(), minlength=8).tolist()
        row["site_owner_changes"] = int((state.plate_id!=prev.plate_id).sum())
        row["drift_xz"] = np.average(v,axis=0,weights=history["states"][-2]["areas"]).tolist()
        tracers.advance(prev,state,v,loss)
        if t in plan["checkpoints"]:
            np.savez_compressed(folder/f"t{t}.npz", **sample(state), thickening_m=trace["thickening_m"])
            print(mode,seed,t,round(perf_counter()-start,1),flush=True)
    tracers.export(folder)
    write_rows(folder/"budget.csv", budgets)
    np.savez_compressed(folder/"events.npz", loss=np.concatenate(losses), birth=np.concatenate(births),
                        boundaries=np.stack(boundaries))
    history["runtime_s"] = perf_counter()-start
    (folder/"history.json").write_text(json.dumps(history,indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("mode", choices=("fixed","epochs","sustained"))
    parser.add_argument("seed", type=int)
    parser.add_argument("--out", type=Path, default=Path("../runs/m9"))
    args=parser.parse_args()
    run(args.seed,args.mode,json.loads((args.out/"plan.json").read_text()),args.out)
