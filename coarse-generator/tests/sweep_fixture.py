"""Matched contact experiments. Use the same probe with either source tree."""
import argparse
from pathlib import Path
from time import perf_counter

import numpy as np

from coarse_world.grid import Grid
from coarse_world.horizon import ledger, write_rows
from coarse_world.refinement import fractional_step
from coarse_world.tectonics import controlled_arc


def run(dt, drift, geometry="straight", duration=48):
    diagonal = geometry == "oblique"
    grid = Grid(96,192) if diagonal else Grid(128,96)
    w, f = controlled_arc(grid)
    z,x = np.indices(grid.shape)
    if diagonal:
        w.plate_id[:] = (2*x+z)%192 < 96
        w.age_steps[:] = np.where(w.plate_id,70,130)
    v = np.array([[.3125,0.],[0.,0.]]) + drift
    if geometry == "shear":
        v[0] = v[1] + [0,.5]
    rem = np.zeros_like(v)
    rows, ids = [], []
    expected = 0 if geometry == "shear" else duration*.3125*grid.nz
    start = perf_counter()
    for i in range(round(duration/dt)):
        old, trace = w, {}
        w,b,r = fractional_step(grid,old,f,v,dt,rem,trace)
        ledger(old,w,trace,b)
        moved = np.rint(rem+dt*v-r).astype(int)
        rem = r
        loss = trace["loss_cause"]
        sub = loss == 2
        counts = trace["arrivals"]
        ids.extend(old.crust_id[sub].tolist())
        assert np.array_equal(old.crust_id[sub],trace["subducted_id"][sub])
        assert not np.isin(old.crust_id[loss>0],w.crust_id).any()
        assert not old.crust_type.any() and not w.crust_type.any()
        rows.append(dict(t=(i+1)*dt, dx0=moved[0,0], dx1=moved[1,0],
            dz0=moved[0,1], dz1=moved[1,1], arrivals=int(counts.sum()),
            contested_arrivals=int(counts[counts>1].sum()),
            candidates=int(trace["converging_sources"].sum()),
            ocean0_m=old.thickness_m[sub & (old.plate_id==0)].sum(),
            ocean1_m=old.thickness_m[sub & (old.plate_id==1)].sum(), continental_m=0,
            numerical0_m=old.thickness_m[(loss==4)&(old.plate_id==0)].sum(),
            numerical1_m=old.thickness_m[(loss==4)&(old.plate_id==1)].sum(),
            trench_cells=int((w.trench_m<0).sum()),arc_cells=int((w.arc_m>0).sum()),
            uplift_m=w.uplift_m.sum(),**b))
    totals = {k:sum(r[k] for r in rows) for k in rows[0] if k not in
              ("t","step","sum_thickness_m","continental_cells")}
    err = totals["ocean0_m"]+totals["ocean1_m"]-expected*7000
    assert len(set(ids)) == len(ids)
    return dict(geometry=geometry,dt=dt,drift_x=drift[0],drift_z=drift[1],
                duration=duration,expected=expected,error_m=abs(err),
                relative_error=abs(err)/(expected*7000) if expected else None,
                runtime_s=perf_counter()-start,**totals),rows,ids,w


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    ap.add_argument("--legacy",action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True)
    results = []
    for shape in (["straight"] if args.legacy else ["straight","oblique","shear"]):
        for drift in [(0.,0.),(.4375,0.)] + ([] if args.legacy else [(-1.,-1.),(.4375,-.375),(.1,.2)]):
            for dt in (1.,.5,.25):
                summary,rows,ids,w = run(dt,drift,shape)
                if not args.legacy:
                    assert summary["error_m"]==summary["numerical_removals"]==summary["uplift_m"]==0,summary
                    shift = np.trunc(np.array(drift)*48).astype(int)
                    undo = lambda a: np.roll(a,tuple(-shift[::-1]),axis=(0,1))
                    if drift==(0.,0.) and dt==1:
                        base = w
                    for k in ("plate_id","thickness_m","age_steps"):
                        # Age at floor creation is quantized to the numerical tick.
                        e = np.max(np.abs(undo(getattr(w,k))-getattr(base,k)))
                        summary[k+"_max_error"] = e
                        assert e <= (1 if k=="age_steps" else 0)
                name = f"{shape}-{drift[0]}-{drift[1]}-{dt}"
                write_rows(args.out/(name+".csv"),rows)
                np.save(args.out/(name+".npy"),np.asarray(ids,dtype=int))
                results.append(summary)
                print(name,summary["subducted"],summary["error_m"],flush=True)
    write_rows(args.out/"results.csv",results)
