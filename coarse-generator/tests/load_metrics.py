"""Geography on raw checkpoints. All sea levels chosen once on the initial map."""
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.ndimage import maximum_filter, minimum_filter

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.water import distance_to_land, marine_mask
from load_world import ROOT, PLAN
from stock_geometry import geography

BASE = Path("../runs/m10")
PILOT, HOLD = PLAN["pilot"],PLAN["holdout"]
CASES = ([(a,s) for s in PILOT for a in ("after","cluster-old","process","cluster","footprint","broad")]
         + [(a,s) for s in HOLD for a in ("process","footprint")]
         + [(a,2026) for a in ("local","taper","ridge")])


def folder(arm,seed):
    if arm in ("after","cluster-old"):
        return BASE/arm.split("-")[0]/str(seed)
    return ROOT/arm/str(seed)


def history(arm,seed):
    return json.loads((folder(arm,seed)/"history.json").read_text())


def level(arm,seed):
    if arm=="footprint":
        arm="process"
    with np.load(folder(arm,seed)/"t0.npz") as w:
        return np.quantile(w["elevation_m"],.70)


def fields(arm,seed,t):
    with np.load(folder(arm,seed)/f"t{t}.npz") as w:
        return {k:w[k] for k in ["crust_id","crust_type","age_steps","birth_source","plate_id",
                                  "elevation_m","thickness_m","uplift_m","extension"]}


def variants(arm,seed,initial):
    yield "fixed",level(arm,seed)
    if arm in ("process","footprint"):
        for p in (30,35,40):
            if p!=30 or arm=="footprint":
                yield f"start{p}",np.quantile(initial,1-p/100)


def metrics(w,datum,base):
    a,land,inland,offshore = geography(w,datum,PLAN["distances"])
    gain = w["uplift_m"]/.14
    exposed = land & (w["elevation_m"]<=base)
    ranks = wrapped_labels(land)
    sizes = np.bincount(ranks.ravel())
    a.update(deep=(inland>=32).sum(),continental=w["crust_type"].mean(),
             gained=exposed.sum(),new_ocean=(exposed & (w["crust_type"]==0)).sum(),
             new_narrow=(exposed & (inland<8)).sum(),new_broad=(exposed & (inland>=16)).sum(),
             gained_big=(exposed & (sizes[ranks]>=1024)).sum(),
             new_lowland=(exposed & (gain<10000) & (w["crust_type"]==1)).sum())
    return a


def relief(w,datum):
    e = w["elevation_m"]-datum
    gain = w["uplift_m"]/.14
    rock = w["crust_type"]==1
    dry = e>0
    high = gain>=10000
    # Discard any window straddling coast or high-gain boundary.
    full = minimum_filter(dry,size=9,mode="wrap")
    belt = minimum_filter(high,size=9,mode="wrap")
    other = minimum_filter(~high,size=9,mode="wrap")
    amplitude = maximum_filter(e,size=9,mode="wrap")-minimum_filter(e,size=9,mode="wrap")
    room = .55*(w["thickness_m"]-gain)-gain
    result = {}
    for k,mask in (("dry",dry),("belt",full & belt),("other",full & other)):
        a = amplitude[mask]
        result.update({k+"_cells":mask.sum(), k+"_low":(mask & (e<1000)).sum(),
                       k+"_middle":(mask & (e>=1000)&(e<2500)).sum(),k+"_tall":(mask & (e>=2500)).sum(),
                       k+"_cap":(mask & rock & (room<1)).sum(),
                       k+"_p50":np.median(a) if a.size else None,
                       k+"_p90":np.percentile(a,90) if a.size else None,
                       k+"_moderate_range":((a>=200)&(a<800)).sum()})
    return result


def main():
    start = perf_counter()
    rows,stats,curves,motion,totals = [],[],[],[],[]
    for arm,seed in CASES:
        a = history(arm,seed)
        parent = {"cluster":"cluster-old","footprint":"process","broad":"process","ridge":"process"}.get(arm,"after")
        if seed in HOLD and arm=="process":
            parent = arm
        b = history(parent,seed)
        assert a["states"][0]["velocity_xz"]==b["states"][0]["velocity_xz"]
        different = [u["step"] for u,v in zip(a["states"],b["states"]) if u["velocity_xz"]!=v["velocity_xz"]]
        motion.append(dict(arm=arm,seed=seed,parent=parent,first_next=min(different,default=None),
                           splits=sum(k["kind"]=="split" for k in a["events"]),runtime=a["runtime_s"],
                           active=sum(n>0 for n in a["states"][-1]["areas"])))
        f = np.genfromtxt(folder(arm,seed)/"budget.csv",delimiter=",",names=True)
        assert len(f)==192
        if "combined_residual" in f.dtype.names:
            keys = ("collision_thickness_m","redistributed_thickness_m","subducted_thickness_m",
                    "unsupported_thickness_m","ocean_created_m","repair_continent_m","repair_ocean_m",
                    "numerical_continent_m","numerical_ocean_m","lower_deleted_m","original_deleted_m",
                    "lower_offered_m","lower_deposited_m","cap_loss_m")
            row = dict(arm=arm,seed=seed,**{k:f[k].sum() if k in f.dtype.names else 0 for k in keys})
            for k in ("active_m","lower_m","original_upper_m","original_lower_m","copy_m","total_m","max_lower_m"):
                row[k] = f[k][-1] if k in f.dtype.names else None
            row.update(residual=np.max(abs(f["combined_residual"])),
                       tag_error=np.max(abs(f["original_residual"])) if "original_residual" in f.dtype.names else None)
            totals.append(row)
        initial = fields(arm,seed,0)
        for t in [0,24,96,192]:
            w = fields(arm,seed,t) if t else initial
            e = w["elevation_m"]
            d = level(arm,seed)
            stats.append(dict(arm=arm,seed=seed,t=t,**relief(w,d)))
            options = list(variants(arm,seed,initial["elevation_m"]))
            if t==192:
                options.append(("diagnostic",np.quantile(e,.70)))
                for v in range(-4000,2001,100):
                    mask = e>v
                    curves.append(dict(arm=arm,seed=seed,datum=v,dry=mask.mean(),
                        ocean_exposed=(mask & (w["crust_type"]==0)).mean(),
                        high_gain=(mask & (w["uplift_m"]>=1400)).mean()))
            for view,v in options:
                rows.append(dict(arm=arm,seed=seed,t=t,view=view,**metrics(w,v,d)))
        print(arm,seed,round(perf_counter()-start,2),flush=True)
        for name,data in (("geography",rows),("relief",stats),("curves",curves),("motion",motion),("totals",totals)):
            if data:
                write_rows(ROOT/f"{name}.csv",data)


if __name__=="__main__":
    main()
