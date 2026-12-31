"""Compare the same physical motion history with three numerical clocks."""
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from matplotlib.figure import Figure

from coarse_world.epochs import turn
from coarse_world.grid import Grid
from coarse_world.horizon import ledger, sample, write_rows
from coarse_world.refinement import fractional_step
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, initialize, controlled_arc

ROOT = Path("../runs/m9/refine")


def trial(dt, control=False, faces=False):
    start = perf_counter()
    seed, grid = 2026, Grid(128,96)
    if control:
        w, f = controlled_arc(grid)
    else:
        w, f = initialize(grid, seed, Config(ocean_arcs=True, subduction=Subduction()))
    direction = f.velocity_xz
    remainder = np.zeros_like(direction, float)
    rows, commands = [], []
    for i in range(int(48/dt)):
        if not control and i and (i*dt)%12==0:
            direction = turn(seed,int(i*dt/12),direction,set())
        v = .75 * direction
        if (i*dt)%12==0:
            commands.append(v.tolist())
        old, trace = w, {}
        w, b, remainder = fractional_step(grid,w,f,v,dt,remainder,trace, faces=faces)
        ledger(old,w,trace,b)
        rows.append(dict(t=w.step*dt, dt=dt, residual_cells=abs(remainder).max(),
                         arc_cells=int((w.arc_m>0).sum()), **b))
    stem = ("faces-" if faces else "") + ("control" if control else "world")+f"-{dt:g}"
    write_rows(ROOT/f"{stem}.csv", rows)
    np.savez_compressed(ROOT/f"{stem}.npz", **sample(w), commands=commands)
    totals = {k:sum(r[k] for r in rows) for k in ("removed","numerical_removals","numerical_fills",
             "subducted","collision","ocean_births","breakup_cells")}
    return w, rows, dict(name=stem, **totals, mean_active_arc_cells=np.mean([r["arc_cells"] for r in rows]),
                         runtime_s=perf_counter()-start)


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True, parents=True)
    fig=Figure(figsize=(12,6),layout="constrained")
    axes=fig.subplots(2,1)
    results=[]
    for j, control in enumerate([False,True]):
        for dt in (1,.5,.25):
            state, rows, stats = trial(dt,control)
            if dt==1:
                base=state
            stats.update(same_site=float(np.mean(state.crust_id % state.crust_id.size ==
                                               base.crust_id % state.crust_id.size)),
                         same_owner=float(np.mean(state.plate_id==base.plate_id)),
                         height_mae=float(abs(state.elevation()-base.elevation()).mean()),
                         thickness_mae=float(abs(state.thickness_m-base.thickness_m).mean()))
            results.append(stats)
            axes[j].step([r["t"] for r in rows], [r["arc_cells"] for r in rows],
                         where="post",label=f"dt = {dt:g}",alpha=.8)
        axes[j].legend(loc="upper right", ncols=3)
        axes[j].set(xlim=(36,48),ylabel="Active arc cells",title="Controlled consumption" if control else "Seed 2026")
    axes[-1].set_xlabel("Elapsed model units")
    for control in (False,True):
        for dt in (1,.5,.25):
            state, rows, stats = trial(dt,control,True)
            if dt==1:
                corrected=state
            axes[int(control)].step([r["t"] for r in rows],[r["arc_cells"] for r in rows],where="post",color="black",lw=1,ls=":",label="Active faces" if dt==1 else None)
            axes[int(control)].legend(loc="upper left", ncols=4)
            stats.update(height_mae=float(abs(state.elevation()-corrected.elevation()).mean()))
            results.append(stats)
            with np.load(ROOT/(stats["name"].removeprefix("faces-")+".npz")) as original:
                for k in ("crust_id","plate_id","thickness_m","age_steps","extension","uplift_m"):
                    np.testing.assert_array_equal(getattr(state,k),original[k])
    fig.savefig(ROOT/"pulses.png",dpi=125)
    (ROOT/"results.json").write_text(json.dumps(results,indent=2))
