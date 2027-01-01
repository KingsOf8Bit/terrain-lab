"""Matched M21 diagnostics. Run with root, seed, then arm names."""
from collections import defaultdict
from pathlib import Path
import json
import sys

import numpy as np
from scipy import ndimage

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from belts_metrics import streaks
from coasts_metrics import components, shelves
from coasts_review import fields, topology
from drainage_review import compare_routes
from inland_review import regions
from remnant_review import shares, budget


def banks(d):
    h,v,sea = d["h"],d["volcanic_m"],d["marine"]
    bank = sea & (h>=-500) & (h-v < -500) & (d["crust_type"]==0)
    edges = []
    for axis in (0,1):
        for sign in (-1,1):
            def shift(a):
                return np.roll(a,sign,axis)
            m = bank & (shift(h)<-500)
            edges.append(np.array([a[m] for a in (
                h-shift(h),v-shift(v),d["plate_id"]!=shift(d["plate_id"]),
                d["crust_type"]!=shift(d["crust_type"]),shift(v)<1)]))
    drop,dv,plate,material,end = np.hstack(edges)
    steep = drop>2000
    return dict(edges=len(drop),p90=np.percentile(drop,90) if len(drop) else 0,
                steep_edges=steep.sum(),stock_edges=(steep&(dv>drop*.75)).sum(),
                plate_edges=plate[steep].sum(),material_edges=material[steep].sum(),
                zero_edges=end[steep].sum())


def river(d,ref):
    def mouths(a,n):
        indices = np.argsort(-np.where(a["marine"],a["runoff"],0).ravel())[:n]
        for idx in indices:
            mask = np.zeros_like(a["marine"])
            mask.flat[idx] = True
            yield idx,shares(a,mask)
    updated = list(mouths(d,10))
    for rank,(idx,a) in enumerate(mouths(ref,3),1):
        shared,k = max((np.minimum(a,b).sum(),i) for i,b in updated)
        z,x = divmod(idx,d["h"].shape[1])
        i,j = divmod(k,d["h"].shape[1])
        yield dict(rank=rank,z=z,x=x,q=a.sum(),new_z=i,new_x=j,new_q=d["runoff"][i,j],shared=shared)


def ledger(path):
    v,_ = budget(path)
    b,s = (np.genfromtxt(path/f"{k}.csv",names=True,delimiter=",") for k in ("budget","surface"))
    assert len(b)==len(s)==192
    assert max(abs(b["combined_residual"]))<.001
    assert max(abs(s["residual"]))<1e-6 and s["offshore"].min()>-1e-6
    error = (s["deposited"]-s["recycled"]-s["retired"]).sum()-s["stock"][-1]
    assert abs(error)<1e-5
    return dict(**v,export=s["offshore"].sum(),stored=s["stock"][-1],sediment_error=error,
                tectonic_error=max(abs(b["combined_residual"])),
                capture=s["platform_capture"].sum() if "platform_capture" in s.dtype.names else 0.)


def screen(path,t):
    hist = json.loads((path/"history.json").read_text())
    d = fields(path,t,hist["datum"])
    sea,h = d["marine"],d["h"]
    v = d["volcanic_m"]
    cont = d["crust_type"]==1
    old = (v>=500)&cont&(t-d["last_arc_step"]>=12)
    stats,labels,sites,groups = components(d)
    stats.update(**shelves(h,sea)[0],**banks(d),dry=(h>0).sum(),mainland=v[cont].sum(),
                 cones=(cont&(v>=500)).sum(),old=old.sum(),old_dry=(old&(h>0)).sum(),
                 grooves=streaks(d["cut_m"]-d["sediment_m"],~sea).sum())
    stats["gentle_shelf"] = stats.pop("gentle")
    return d,stats,labels,sites,groups


def inspect(root,seed,arm):
    folder = root/arm/seed
    base = root/"platform"/seed
    out = root/"analysis"/seed/arm
    out.mkdir(parents=True,exist_ok=True)
    hist = json.loads((folder/"history.json").read_text())
    ref = json.loads((base/"history.json").read_text())
    assert ref["states"]==hist["states"] and ref["datum"]==hist["datum"]
    assert (base/"budget.csv").read_bytes()==(folder/"budget.csv").read_bytes()
    tables = defaultdict(list)
    tables["budget"].append(ledger(folder))
    for t in (0,24,96,192):
        d,stats,labels,sites,groups = screen(folder,t)
        c = d if folder==base else fields(base,t,hist["datum"])
        np.testing.assert_array_equal(c["crust_id"],d["crust_id"])
        h = d["h"]
        with np.load(folder/f"t{t}.npz") as w:
            sag = w["subsidence_m"] if "subsidence_m" in w else 0.
            np.testing.assert_allclose(w["reference_m"]+w["massif_m"]+w["volcanic_gross_m"]-sag,
                                       w["tectonic_m"],atol=1e-8,rtol=0)
            stats.update(sag=np.sum(sag),folded=np.sum(w["fold_step"]>0) if "fold_step" in w else 0)
        if not t:
            original = d["crust_id"][shelves(h,d["marine"])[1]]
        broad = shelves(h,d["marine"])[1]
        stats.update(same_platform=(broad&np.isin(d["crust_id"],original)).sum(),
                     continental_platform=(broad&(d["crust_type"]==1)).sum())
        rock = c["tectonic_m"]-hist["datum"]
        high = (rock>2000)&ndimage.minimum_filter(rock>0,21,mode="wrap")
        stats.update(high_lakes=(high&(d["lake_depth_m"]>0)).sum())
        tables["maps"].append(dict(t=t,seconds=hist["runtime_s"],**stats,
                                   **compare_routes(c,d),**regions(h,1)[0]))
        clean_map(d["elevation_m"],hist["datum"],out/f"t{t}.png")
        if t:
            topology(tables,d,c,labels,sites,groups)
        if t==192:
            tables["rivers"].extend(river(d,c))
    for k,rows in tables.items():
        if rows:
            write_rows(out/f"{k}.csv",rows)
    print(seed,arm,tables["maps"][-1],flush=True)


if __name__=="__main__":
    for arm in sys.argv[3:]:
        inspect(Path(sys.argv[1]),sys.argv[2],arm)
