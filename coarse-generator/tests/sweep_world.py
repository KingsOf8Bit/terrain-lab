"""Fixed-datum audit for the archived and corrected source trees."""
import argparse
from dataclasses import asdict, replace
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np

from coarse_world import epochs
from coarse_world.grid import Grid
from coarse_world.horizon import CAUSES, ledger, sample, write_rows
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, advance, initialize
from coarse_world.water import calibrate, marine_mask, ocean_draw

STATES = ("dry","isolated","sea")
ROOT = Path(os.environ.get("SWEEP_ROOT","../runs/m10"))


def classify(e, datum):
    return (e<=datum).astype(np.int8)+marine_mask(e,datum)


def coverage(a,w):
    land = w.crust_type==1
    return dict(t=w.step, **{k:int((a==i).sum()) for i,k in enumerate(STATES)},
                continental=int(land.sum()), dry_continent=int(land[a==0].sum()),
                marine_continent=int(land[a==2].sum()),
                continent_m=w.thickness_m[land].sum(),ocean_m=w.thickness_m[~land].sum())


def transitions(before,after):
    counts = np.bincount((3*before+after).ravel(),minlength=9)
    return {k+"_"+l:int(counts[3*i+j]) for i,k in enumerate(STATES)
            for j,l in enumerate(STATES)}


def reconcile(grid,prev,w,v,tr,b,old,new):
    """Two independent decompositions. Site changes can include advection."""
    z,x = np.indices(grid.shape)
    dx,dz = v[prev.plate_id].transpose(2,0,1)
    dst = grid.index(x+dx,z+dz)
    loss = tr["loss_cause"]
    live = loss==0
    assert np.array_equal(live,prev.crust_id==w.crust_id[dst])
    birth = tr["arrivals"]==0
    row = dict(t=w.step,**transitions(old,new))
    arrive = new[dst]
    thinner = w.extension[dst]>prev.extension
    thicker = tr["thickening_m"][dst]>0
    for key,mask in (("thinned",thinner&~thicker),("thickened",thicker&~thinner),
                     ("both",thicker&thinner),("unattributed",~thicker&~thinner)):
        chosen = live & mask
        changes = transitions(old[chosen],arrive[chosen])
        row.update({key+"_"+k:n for k,n in changes.items()})
    for i,kind in enumerate(STATES):
        for j,cause in enumerate(CAUSES[1:],1):
            row["lost_"+cause+"_"+kind] = int(((loss==j)&(old==i)).sum())
        for j,cause in enumerate(("spread","breakup","repair","stretch"),1):
            row["born_"+cause+"_"+kind] = int(((new==i)&birth&(w.birth_source==j)).sum())
        delta = int((new==i).sum()-(old==i).sum())
        row["net_"+kind] = delta
        assert delta == ((arrive[live]==i).sum()-(old[live]==i).sum()
                         +(new[birth]==i).sum()-(old[~live]==i).sum())
    # Stretch occurs before removal. Any ocean numerical loss is unchanged
    # by stretch, so subtract it from the post-stretch loss total.
    no = prev.thickness_m[(loss==4)&(prev.crust_type==0)].sum()
    rc = b["repair_thickness_m"]-w.thickness_m[tr["repair"]&(w.crust_type==0)].sum()
    nc = b["numerical_removals_thickness_m"]-no
    dc = rc-nc-b["collision_thickness_m"]+b["redistributed_thickness_m"]
    do = (b["created_thickness_m"]-rc-no-b["subducted_thickness_m"]
          -b["unsupported_thickness_m"])
    b.update(continent_repair_m=rc,continent_numeric_loss_m=nc,ocean_numeric_loss_m=no,
             ocean_repair_m=b["repair_thickness_m"]-rc,continent_delta_m=dc,ocean_delta_m=do)
    for rock,expected in enumerate((do,dc)):
        actual = w.thickness_m[w.crust_type==rock].sum()-prev.thickness_m[prev.crust_type==rock].sum()
        assert abs(actual-expected)<.001,(rock,actual,expected,b)
    return row


def run(seed,arm,root,freeze_after=None):
    start = perf_counter()
    plan = json.loads((root/"plan.json").read_text())
    g = Grid(*plan["grid"])
    folder = (root if freeze_after is None else root/"matched")/arm/str(seed)
    folder.mkdir(parents=True)
    config = Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    w,f = initialize(g,seed,config,clustered=arm=="cluster")
    target = ocean_draw(seed)
    datum = calibrate(w.elevation(),target)
    if arm=="cluster":
        datum = float(np.quantile(w.elevation(),.70))
        target = None
    h = dict(seed=seed,freeze_after=freeze_after,arm=arm,settings=asdict(config),events=[],datum=datum,
             target=target,area_blocks2=g.cell_blocks**2)
    epochs.record(h,w,f.velocity_xz)
    a = classify(w.elevation(),datum)
    stocks,budgets,flows = [coverage(a,w)],[],[]
    np.savez_compressed(folder/"t0.npz",**sample(w))
    maps = {k:np.zeros(g.shape,np.int16) for k in ("active","repair","collision","opening")}
    for t in range(1,plan["checkpoints"][-1]+1):
        prev,old,v,tr = w,a,f.velocity_xz,{}
        w,b = advance(g,prev,f,tr)
        ledger(prev,w,tr,b)
        a = classify(w.elevation(),datum)
        flows.append(reconcile(g,prev,w,v,tr,b,old,a))
        period = plan["turn_period"]
        if freeze_after is None or t<=freeze_after:
            f = epochs.reorganize(g,prev,w,f,seed,h["events"],period)
        elif t%period==0:
            f = replace(f,velocity_xz=epochs.turn(seed,t//period,f.velocity_xz,set()))
        epochs.record(h,w,f.velocity_xz)
        stocks.append(coverage(a,w))
        kind = tr["boundary_type"]
        b.update(active_sites=int(((kind==4)|(kind==7)).sum()),
                 collision_sites=int((kind==3).sum()),opening_sites=int((kind==2).sum()))
        budgets.append(b)
        maps["active"] += (kind==4)|(kind==7)
        maps["repair"] += kind==6
        maps["collision"] += kind==3
        maps["opening"] += kind==2
        if t in plan["checkpoints"]:
            np.savez_compressed(folder/f"t{t}.npz",**sample(w),**maps,
                                thickening_m=tr["thickening_m"],boundary=kind)
            for a_map in maps.values():
                a_map.fill(0)
            print(arm,seed,t,round(perf_counter()-start,2),flush=True)
    write_rows(folder/"budget.csv",budgets)
    write_rows(folder/"stocks.csv",stocks)
    write_rows(folder/"transitions.csv",flows)
    h["runtime_s"] = perf_counter()-start
    (folder/"history.json").write_text(json.dumps(h,indent=1))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("arm",choices=("before","after","cluster"))
    p.add_argument("seed",type=int)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--freeze-after",type=int)
    args = p.parse_args()
    run(args.seed,args.arm,args.root,args.freeze_after)
