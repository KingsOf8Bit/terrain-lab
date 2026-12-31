"""Sustained pilot. Never pass sea level into transport."""
import argparse
from dataclasses import asdict
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np

from coarse_world import epochs, tectonics
from coarse_world.export import write_fields
from coarse_world.grid import Grid
from coarse_world.horizon import ledger, write_rows
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coarse_world.water import marine_mask

ROOT = Path(os.environ.get("LOAD_ROOT", "../runs/m12"))
PLAN = json.loads((Path(__file__).with_name("load_plan.json")).read_text())


def run(args):
    start = perf_counter()
    grid = Grid(*PLAN["grid"])
    folder = ROOT/args.arm/str(args.seed)
    folder.mkdir(parents=True)
    cfg = tectonics.Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    opts = Processes(underthrust=not args.baseline,distributed_rift=not (args.baseline or args.local),
                     evolving_supply=args.supply,core_offset=args.offset,
                     tapered_rift=args.taper,shortening_sigma=args.sigma)
    state,motion = tectonics.initialize(grid,args.seed,cfg,clustered=args.cluster,processes=opts)
    initial = state.elevation()
    levels = {str(round(100*p)):float(np.quantile(initial,1-p)) for p in PLAN["initial_dry"]}
    hist = dict(plan=PLAN,settings=asdict(cfg),options=asdict(opts),args=vars(args),datum=levels,
                events=[],pitch=grid.cell_blocks)
    (folder/"config.json").write_text(json.dumps(hist,indent=2))
    rows = []
    initial_m = (state.thickness_m*state.crust_type).sum()
    deleted = 0.
    for t in range(max(PLAN["snapshots"])+1):
        if t:
            old,tr = state,{}
            state,b = tectonics.advance(grid,old,motion,tr)
            ledger(old,state,tr,b)
            motion = epochs.reorganize(grid,old,state,motion,args.seed,hist["events"],PLAN["turn"])
            loss = tr["loss_cause"]==4
            numeric_ocean = old.thickness_m[loss & (old.crust_type==0)].sum()
            repair_ocean = state.thickness_m[tr["repair"] & (state.crust_type==0)].sum()
            b.update(numerical_ocean_m=numeric_ocean,numerical_continent_m=b["numerical_removals_thickness_m"]-numeric_ocean,
                     repair_ocean_m=repair_ocean,repair_continent_m=b["repair_thickness_m"]-repair_ocean)
            lower = b.get("lower_m",0.)
            active = (state.thickness_m*state.crust_type).sum()
            total = state.thickness_m.sum()+lower
            residual = (total-old.thickness_m.sum()-getattr(old,"buried_m",np.zeros(1)).sum()
                        -b["created_thickness_m"]+b["subducted_thickness_m"]+b["unsupported_thickness_m"]
                        +b["numerical_removals_thickness_m"]+b.get("lower_deleted_m",0.)+b["cap_loss_m"])
            assert abs(residual)<.001, residual
            b.update(active_m=active,continent_all_m=active+lower,total_m=total,combined_residual=residual)
            if opts.underthrust:
                deleted += b["original_deleted_m"]
                original = state.original_m + state.buried_original_m
                assert (state.original_m<=state.thickness_m+.001).all()
                assert (state.buried_original_m<=state.buried_m+.001).all()
                assert not original[state.crust_type==0].any()
                assert abs(original.sum()+deleted-initial_m)<.001
                b.update(original_m=original.sum(),original_residual=original.sum()+deleted-initial_m,
                         copy_m=active+lower-original.sum(),max_lower_m=state.buried_m.max())
            e = state.elevation()
            level = levels["30"]
            dry = e>level
            sea = marine_mask(e,level)
            b.update(dry=dry.sum(),marine=sea.sum(),enclosed=(~dry & ~sea).sum())
            if opts.underthrust:
                b.update(original_under_dry=original[dry].sum(),original_under_sea=original[sea].sum())
            rows.append(b)
        else:
            e = initial
        epochs.record(hist,state,motion.velocity_xz)
        if t in PLAN["snapshots"]:
            layers = {k:v for k,v in vars(state).items() if k!="step"}
            if t:
                layers.update({k:tr[k] for k in ("thickening_m","boundary_type","breakup","stretched","repair","collision_load_m")})
            write_fields(folder/f"t{t}.npz",e,levels["30"],**layers)
            with np.load(folder/f"t{t}.npz") as data:
                np.testing.assert_array_equal(data["elevation_m"],e)
            print(args.arm,args.seed,t,round(perf_counter()-start,2),
                  [round((e>d).mean()*100,3) for d in levels.values()],round(state.crust_type.mean()*100,3),flush=True)
            if rows:
                write_rows(folder/"budget.csv",rows)
            hist["runtime_s"] = perf_counter()-start
            (folder/"history.json").write_text(json.dumps(hist))
        if t and t==args.stop:
            break


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("arm")
    p.add_argument("seed",type=int)
    p.add_argument("--stop",type=int,default=192)
    p.add_argument("--offset",type=float,default=0.)
    p.add_argument("--sigma",type=float,default=8.)
    for name in ("cluster","local","supply","baseline","taper"):
        p.add_argument("--"+name,action="store_true")
    run(p.parse_args())
