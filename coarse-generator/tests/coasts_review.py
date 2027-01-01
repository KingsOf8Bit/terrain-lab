"""Replay audits from saved fields. One folder per variant and seed."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from coarse_world.drainage import connected
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from belts_metrics import streaks
from coasts_metrics import components, phases, shelves, straight
from drainage_review import compare_routes, totals
from geography_metrics import gateways
from remnant_review import budget, shares

STEPS = (0, 24, 96, 192)


def fields(folder, t, datum):
    with np.load(folder/f"t{t}.npz") as f:
        d = {k:f[k] for k in ("elevation_m marine seeds tectonic_m volcanic_m last_arc_step "
             "arc_target_m crust_type crust_id age_steps sediment_m trench_m plate_id cut_m "
             "lake_depth_m runoff receiver secondary secondary_share loss outlet basin overflow").split()}
    h = d["elevation_m"]-datum
    np.testing.assert_array_equal(d["elevation_m"], d["tectonic_m"]-d["cut_m"]+d["sediment_m"])
    np.testing.assert_array_equal(connected(h,0.,d["seeds"]), d["marine"])
    np.testing.assert_allclose(d["loss"].sum()+d["runoff"][d["marine"]].sum(),
                               (~d["marine"]).sum(), rtol=0, atol=1e-6)
    return dict(d, t=t, h=h)


def topology(tables, d, ref, labels, sites, groups):
    t = d["t"]
    pockets = gateways(ref["h"], ref["marine"], 1)[0]
    now, width, depth = gateways(d["h"], d["marine"], 1)
    rows = []
    for k,(p, _) in enumerate(pockets):
        i = p["z"],p["x"]
        rows.append(dict(t=t,id=k+1,**p, open=d["marine"][i], bed=d["h"][i],
                         passage=width[i], sill=depth[i], pockets=len(now), phases_open=0 if t==192 else None))
    if t==192:
        for site in sites:
            site.update(phases=0, separate=0)
        records = []
        for k,(members,gap) in enumerate(groups):
            records.append(dict(id=k+1, count=len(members), nearest=gap,
                ids=" ".join(str(p["id"]) for p in members),
                sizes=" ".join(str(p["area"]) for p in members),
                volcanic=sum(p["kind"]=="volcanic" for p in members), multi=0, three=0))
        for z,x,h,sea,links in phases(d,labels):
            _, w, dep = gateways(h,sea,4)
            for row in rows:
                i = ((row["z"]+z)//4%h.shape[0],(row["x"]+x)//4%h.shape[1])
                row["phases_open"] += int(sea[i])
                tables["passages"].append(dict(z=z,x=x,id=row["id"],open=sea[i],width=w[i],depth=dep[i]))
            owners = defaultdict(set)
            for k, hits in links.items():
                for hit in hits:
                    owners[hit].add(k)
            for site in sites:
                hits = links.get(site["id"],set())
                site["phases"] += bool(hits)
                site["separate"] += any(len(owners[j])==1 for j in hits)
            for row,(members,_) in zip(records,groups):
                bodies = set()
                # Match at most one distinct dry body per original island.
                for p in members:
                    hits = links.get(p["id"],set())-bodies
                    if hits:
                        bodies.add(min(hits))
                row["multi"] += len(bodies)>=2
                row["three"] += len(bodies)>=3
                tables["clusters"].append(dict(z=z,x=x,id=row["id"],bodies=len(bodies)))
        tables["groups"].extend(records)
        tables["sites"].extend(sites)
    tables["gates"].extend(rows)


def mouths(tables, d, ref):
    sea = d["marine"]
    q0 = np.where(ref["marine"],ref["runoff"],0)
    q = np.where(sea,d["runoff"],0)
    z,x = np.indices(q.shape)
    nz,nx = q.shape
    for rank, idx in enumerate(np.argsort(-q0.ravel())[:10],1):
        a,b = divmod(idx,nx)
        dist = np.hypot((z-a+nz//2)%nz-nz//2,(x-b+nx//2)%nx-nx//2)
        near = dist<=5
        common = None
        if q[a,b] < .8*q0[a,b]:
            common = np.minimum(shares(ref,dist==0),shares(d,near)).sum()
        tables["mouths"].append(dict(t=d["t"],rank=rank,z=a,x=b,q=q0[a,b],updated=q[a,b],
            before=q0[near].sum(),after=q[near].sum(),matched=common))


def run(root, seed, arm):
    control, folder = root/"baseline"/seed, root/arm/seed
    out = root/"analysis"/seed/arm
    out.mkdir(exist_ok=True,parents=True)
    tables = defaultdict(list)
    h, ref = [json.loads((f/"history.json").read_text()) for f in (folder,control)]
    for k in ("settings","options","states","events","datum","massif_model","pitch","dt","turn","snapshots"):
        assert h[k]==ref[k],k
    for k,v in h["args"].items():
        if k not in ("out", "curved_fronts", "setback", "arc_centres", "shelf_settling"):
            assert v==ref["args"][k],k
    for k,v in h["surface_model"].items():
        if k!="shelf_settling":
            assert v==ref["surface_model"][k]
    assert (control/"budget.csv").read_bytes()==(folder/"budget.csv").read_bytes()
    v, ledger = budget(folder)
    flux = np.genfromtxt(folder/"surface.csv",names=True,delimiter=",")
    shelf = flux["shelf"].sum() if "shelf" in flux.dtype.names else 0.
    assert flux["offshore"].min()>=-1e-6
    assert len(flux)==len(ledger)==192
    assert np.abs(flux["residual"]).max() < 1e-6
    np.testing.assert_allclose(flux["deposited"], flux["reaches"]+flux["lakes"]+
        flux["mouths"]+flux["creep"]+(flux["shelf"] if "shelf" in flux.dtype.names else 0.),
        atol=1e-6,rtol=0)
    tables["budget"].append(dict(**totals(folder,h),shelf=shelf))
    tables["volcano"].append(v)
    masks = {}
    for t in STEPS:
        d = fields(folder,t,h["datum"])
        base = fields(control,t,h["datum"]) if arm!="baseline" else d
        for k in ("crust_type","plate_id","crust_id","age_steps"):
            np.testing.assert_array_equal(d[k],base[k])
        if t:
            np.testing.assert_allclose(d["volcanic_m"].sum(),ledger["remaining"][t-1])
        clean_map(d["elevation_m"],h["datum"],out/f"t{t}.png")
        if t==192:
            assert (folder/"t192.png").read_bytes()==(out/"t192.png").read_bytes()
        sea = d["marine"]
        shelfstats, broad = shelves(d["h"],sea)
        masks[f"platform{t}"] = broad
        if not t:
            ids = d["crust_id"][broad]
        live = np.isin(d["crust_id"],ids)
        rock = base["tectonic_m"]-h["datum"]
        high = (rock>2000) & ndimage.minimum_filter(rock>0,21,mode="wrap")
        lakes = d["lake_depth_m"]>0
        stats,labels,sites,groups = components(d)
        if t:
            topology(tables,d,base,labels,sites,groups)
            mouths(tables,d,base)
        if t==192:
            masks["islands"]=labels
        tables["maps"].append(dict(t=t, dry=(d["h"]>0).sum(), marine=sea.sum(), **stats, **shelfstats,
            old_live=live.sum(),still=(live&broad).sum(),drowned=(live&sea&(d["h"]<-200)).sum(),
            emerged=(live&(d["h"]>0)).sum(), **straight(-d["trench_m"]),
            grooves=streaks(d["cut_m"]-d["sediment_m"],~sea).sum(), high_lakes=(high&lakes).sum(),
            lake_changes=(high & (lakes!=(base["lake_depth_m"]>0))).sum(), **compare_routes(base,d)))
    np.savez_compressed(out/"masks.npz",**masks)
    for key,rows in tables.items():
        if rows:
            write_rows(out/(key+".csv"),rows)
    print(seed,arm,round(h["runtime_s"],1),round(v["built"]/1e6,2),tables["maps"][-1],flush=True)


if __name__=="__main__":
    for arm in sys.argv[3:]:
        run(Path(sys.argv[1]),sys.argv[2],arm)
