"""Validate archived replay and reduce the site and material ledgers."""
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from matplotlib.figure import Figure

from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from sweep_world import ROOT, STATES


def read(folder,name):
    with (folder/(name+".csv")).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def history(folder):
    return json.loads((folder/"history.json").read_text())


def reduce(folder,seed,arm,plan):
    h = history(folder)
    rows = read(folder,"stocks")
    flows = read(folder,"transitions")
    budgets = read(folder,"budget")
    size = np.prod(plan["grid"])
    checkpoints,intervals = [],[]
    for t in plan["checkpoints"]:
        s = rows[t]
        checkpoints.append(dict(seed=seed,arm=arm,t=t,datum=h["datum"],target=h["target"],
                         departure=s["sea"]/size-h["target"],
                         **{k:v/size if not k.endswith("_m") else v for k,v in s.items() if k!="t"}))
        if not t:
            start=0
            continue
        sums = {k:sum(r[k] for r in flows[start:t]) for k in flows[0] if k!="t"}
        sums.update({k:sum(r[k] for r in budgets[start:t]) for k in budgets[0]
                     if k.endswith("_m") and k!="sum_thickness_m" or k in
                     ("subducted","collision","unfulfilled_columns","unsupported","numerical_removals",
                      "continental_splits","numerical_fills","repair_continental","numerical_continental_loss")})
        for k in ("unfulfilled_columns","unfulfilled_m"):
            sums.setdefault(k,None)
        for state in STATES:
            assert sums["net_"+state] == s[state]-rows[start][state]
            assert sums["net_"+state] == sum(sums[k+"_"+state]-sums[state+"_"+k] for k in STATES)
        sums["gross_wet"] = sums["dry_sea"]+sums["dry_isolated"]
        sums["gross_dry"] = sums["sea_dry"]+sums["isolated_dry"]
        intervals.append(dict(seed=seed,arm=arm,start=start,end=t,**sums))
        start=t
    return checkpoints,intervals


def compare(seed,plan):
    folders = [ROOT/k/str(seed) for k in ("before","after")]
    histories = list(map(history,folders))
    a,b = histories
    assert a["datum"]==b["datum"]
    diffs = [i for i,(u,v) in enumerate(zip(a["states"],b["states"]))
             if u["velocity_xz"]!=v["velocity_xz"]]
    print(seed,"first different motion input",min(diffs,default=None))
    fig = Figure(figsize=(15,10.6),layout="constrained")
    axes = fig.subplots(3,4)
    result=[]
    for j,t in enumerate(plan["checkpoints"]):
        file = f"t{t}.npz"
        with np.load(folders[0]/file) as left,np.load(folders[1]/file) as right:
            if seed==2026:
                with np.load(Path("../runs/m9/sustained/seed-2026")/file) as archived:
                    for key in archived:
                        np.testing.assert_array_equal(left[key],archived[key])
            if t==0:
                for key in left:
                    np.testing.assert_array_equal(left[key],right[key])
            e = [w["elevation_m"]-a["datum"] for w in (left,right)]
            for i,label in enumerate(("Original","Corrected")):
                bar = draw_map(axes[i,j],e[i],f"{label}   /   t {t}",**elevation_style(0))
            d=e[1]-e[0]
            im = draw_map(axes[2,j],d,"Elevation change",cmap="RdBu_r",vmin=-2000,vmax=2000)
            result.append(dict(seed=seed,t=t,first_changed_command=min(diffs,default=None),
                different_owners=(left["plate_id"]!=right["plate_id"]).sum(),
                changed_IDs=(left["crust_id"]!=right["crust_id"]).sum(),
                mean_abs_m=abs(d).mean(),max_abs_m=abs(d).max()))
    fig.colorbar(bar,ax=axes[:2],orientation="horizontal",aspect=70,label="m relative to fixed initial datum",pad=.02)
    fig.colorbar(im,ax=axes[2],orientation="horizontal",aspect=70,label="Corrected minus original (m)",extend="both",pad=.02)
    fig.suptitle(f"Seed {seed}   /   sustained motion   /   datum {a['datum']:+.1f} m")
    fig.savefig(ROOT/f"debit-{seed}.png",dpi=120)
    return result


if __name__=="__main__":
    start=perf_counter()
    plan=json.loads((ROOT/"plan.json").read_text())
    stocks,changes,comparisons=[],[],[]
    for seed in plan["long"]:
        comparisons.extend(compare(seed,plan))
        for arm in ("before","after"):
            s,c=reduce(ROOT/arm/str(seed),seed,arm,plan)
            stocks.extend(s)
            changes.extend(c)
    write_rows(ROOT/"coverage.csv",stocks)
    write_rows(ROOT/"intervals.csv",changes)
    write_rows(ROOT/"differences.csv",comparisons)
    print("Audit seconds",perf_counter()-start)
