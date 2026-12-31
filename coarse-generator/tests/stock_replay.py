"""Passive material attribution. No changes to the update or motion schedule."""
from argparse import ArgumentParser
from dataclasses import asdict
import json
import os
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np

from coarse_world import epochs, tectonics as model
from coarse_world.extension import _box
from coarse_world.grid import Grid
from coarse_world.horizon import ledger, sample, write_rows
from coarse_world.subduction import Subduction
from coarse_world.water import distance_to_land
from sweep_world import classify, coverage, reconcile

ROOT = Path(os.environ.get("STOCK_ROOT", "../runs/m11"))


def observe(grid, old, motion):
    # The solver does not retain its two intermediate offers. Capture the exact
    # weights and allocation factors without perturbing even their rounding.
    calls, accepted, trace = [], [], {}
    distribute, accept = model._distribute, model._accept

    def record(load, weight, radius, floor):
        result = distribute(load, weight, radius, floor)
        calls.append((weight, radius, floor))
        return result

    def allocation(offer, capacity):
        result = accept(offer, capacity)
        accepted.append(np.divide(result, offer, out=np.zeros_like(result), where=offer>0))
        return result

    with patch.object(model, "_distribute", record), patch.object(model, "_accept", allocation):
        w,b = model.advance(grid,old,motion,trace)
    return w,b,trace,(calls,accepted)


def allocate(load, stages):
    """Pass any share of the load through both actual acceptance decisions."""
    calls,rates = stages
    if not calls:
        assert not load.any()
        return np.zeros_like(load)
    near,far,second = calls
    a,b = rates
    offered = .3*model._distribute(load,*near)+.7*model._distribute(load,*far)
    return offered*a + b*model._distribute(offered*(1-a),*second)


def tag_step(grid,old,w,v,tr,stages,tags):
    """Real and imaginary components transport two independent volume tags.

    Stretch is a symmetric 7x7 exchange. Repair adds untagged rock. A
    surviving ID can gain tagged volume from other IDs, or lose it to splits.
    """
    land = old.crust_type==1
    split = tr["stretched"]
    donor = tags
    output = np.zeros_like(tags)
    if split.any():
        support = _box(land.astype(float))
        request = np.divide(split,support,out=np.zeros_like(support),where=split)
        donor = tags/(1+_box(request)*land)
        output[split] = _box(donor)[split]/support[split]
    stretch = output.sum()
    assert abs(donor.sum()+stretch-tags.sum())<.001
    loss = tr["loss_cause"]
    assert not np.any(land & ((loss==2)|(loss==3)))
    z,x = np.indices(grid.shape)
    dx,dz = v[old.plate_id].transpose(2,0,1)
    target = grid.index(x+dx,z+dz)
    keep = loss==0
    assert np.array_equal(w.crust_type[target][keep],old.crust_type[keep])
    output[tuple(i[keep] for i in target)] = donor[keep]
    collision = loss==1
    load = np.zeros_like(tags)
    np.add.at(load,tuple(i[collision] for i in target),donor[collision])
    gain = allocate(load,stages)
    output += gain
    residual = output.sum() - tags.sum() + donor[loss==4].sum() + load.sum() - gain.sum()
    assert abs(residual)<.001
    assert not output[w.crust_type==0].any()
    assert (output.imag<=output.real+.001).all()
    assert (output.real<=w.thickness_m+.001).all()
    # A breakup cell is a vacant destination. Follow the former occupant
    # independently, whether advected, merged, or lost in a raster conflict.
    rift = tr["breakup"]
    assert land[rift].all() and (w.crust_type[rift]==0).all()
    stats = dict(stretch=stretch,collision_in=load.sum(),collision_out=gain.sum(),
                 rejected=load.sum()-gain.sum(),numeric=donor[loss==4].sum(),
                 breakup_keep=donor[rift & keep].sum(),breakup_merge=donor[rift & collision].sum(),
                 breakup_numeric=donor[rift & (loss==4)].sum(),residual=residual)
    return output,stats,target


def choose_event(folder,old,w,tr,stages,target):
    """Isolate a single collision by applying the observed linear sharing
    factors backwards. Each wrapped triangular kernel is self-adjoint."""
    def backward(amount, params):
        weight,radius,floor = params
        norm = np.maximum(floor,model._triangular_mean(weight,radius))
        value = model._triangular_mean(amount*weight,radius)
        return np.divide(value,norm,out=np.zeros_like(value),where=norm>0)

    near,far,second = stages[0]
    a,b = stages[1]
    final = a + (1-a)*backward(b,second)
    fraction = .3*backward(final,near)+.7*backward(final,far)
    load = tr["collision_load_m"]
    np.testing.assert_allclose((fraction*load).sum(),tr["thickening_m"].sum(),atol=.001,rtol=0)
    candidates = (tr["arrivals"]==2)&(load>0)
    # Median rejection among two-way collisions, to avoid selecting an extreme.
    values = fraction[candidates]
    loc = np.argmin(np.where(candidates,abs(fraction-np.median(values)),np.inf))
    z,x = np.unravel_index(loc,load.shape)
    src = (target[0]==z)&(target[1]==x)&(tr["loss_cause"]==1)
    sz,sx = np.argwhere(src)[0]
    impulse = np.zeros_like(load)
    impulse[z,x] = load[z,x]
    accepted = allocate(impulse,stages)
    np.testing.assert_allclose(accepted.sum(),fraction[z,x]*load[z,x],atol=.001,rtol=0)
    np.savez_compressed(folder/f"event-{w.step}.npz",accepted=accepted,load=load,
                        fraction=fraction,added=tr["thickening_m"])
    return dict(t=w.step,z=z,x=x,source_z=sz,source_x=sx,loser=old.crust_id[sz,sx],
                winner=w.crust_id[z,x],initial_h=old.thickness_m[sz,sx],incoming=load[z,x],
                placed=accepted.sum(),rejected=load[z,x]-accepted.sum(),recipient_count=(accepted>0).sum(),
                initial_province=old.seed_province[sz,sx],winner_province=w.seed_province[z,x])


def save_day(folder,w,e,a,tr=None):
    cast = dict(crust_id="i4",plate_id="i2",crust_type="u1",age_steps="i2",thickness_m="f4",
                birth_source="u1",uplift_m="f4",extension="f4",arc_m="f4",trench_m="f4",belt_m="f4")
    fields = {k:getattr(w,k).astype(dtype) for k,dtype in cast.items()}
    if tr:
        for k in ("boundary_type","loss_cause","repair","breakup","thickening_m"):
            fields[k]=tr[k].astype("f4" if k=="thickening_m" else "u1")
    np.savez(folder/f"step{w.step}.npz",e=e.astype("f4"),water=a,**fields)


def run(root,seed):
    start=perf_counter()
    plan=json.loads((root/"plan.json").read_text())
    base=Path(plan["reference"])/plan["arm"]/str(seed)
    h=json.loads((base/"history.json").read_text())
    folder=root/str(seed)
    folder.mkdir()
    daily=seed in plan["daily_fields"]
    if daily:
        (folder/"daily").mkdir()
    cfg=model.Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    assert asdict(cfg)==h["settings"]
    g=Grid(*plan["grid"])
    assert epochs.PERIOD==plan["damage_period"]
    w,f=model.initialize(g,seed,cfg)
    e=w.elevation()
    fixed=float(np.quantile(e,.70))
    interior=distance_to_land(e<=fixed)>=32
    tags=w.thickness_m*w.crust_type*(1+1j*interior)
    area=g.cell_blocks**2
    records,flows,events,singles=[],[],[],[]
    for t in range(plan["checkpoints"][-1]+1):
        row=dict(t=t)
        tr=None
        if t:
            prev,old,v=w,a,f.velocity_xz
            w,b,tr,stages=observe(g,prev,f)
            ledger(prev,w,tr,b)
            tags,stats,target=tag_step(g,prev,w,v,tr,stages,tags)
            if t in plan["event_steps"]:
                singles.append(choose_event(folder,prev,w,tr,stages,target))
            f=epochs.reorganize(g,prev,w,f,seed,events,plan["turn_period"])
            e=w.elevation()
        a=classify(e,h["datum"])
        np.testing.assert_array_equal(f.velocity_xz,h["states"][t]["velocity_xz"])
        if t:
            flow=reconcile(g,prev,w,v,tr,b,old,a)
            loss=tr["loss_cause"]
            live=loss==0
            change=live & (w.plate_id[target]!=prev.plate_id)
            rift=tr["breakup"]
            flow.update(b,changed_owners=int(change.sum()),owner_transfer_tag=tags[target][change].real.sum(),
                        breakup_survive=int((rift&live).sum()),breakup_collision=int((rift&(loss==1)).sum()),
                        breakup_numeric=int((rift&(loss==4)).sum()))
            for key,value in stats.items():
                flow["original_"+key]=value.real
                flow["inland_"+key]=value.imag
            flows.append(flow)
        row.update(coverage(a,w),total_m=w.thickness_m.sum(),
                   total_m_blocks2=w.thickness_m.sum()*area,
                   original_ids=((w.birth_step==0)&(w.crust_type==1)).sum(),
                   copied_stock=(w.thickness_m*w.crust_type-tags.real).sum())
        for key,tag in (("original",tags.real),("inland",tags.imag)):
            row.update({key+"_m":tag.sum(),key+"_m_blocks2":tag.sum()*area,
                        key+"_dry":tag[a==0].sum(),key+"_marine":tag[a==2].sum(),
                        key+"_isolated":tag[a==1].sum(),key+"_matched_dry":tag[e>fixed].sum()})
        records.append(row)
        if daily:
            save_day(folder/"daily",w,e,a,tr)
        if t in plan["checkpoints"]:
            with np.load(base/f"t{t}.npz") as ref:
                for k,val in sample(w).items():
                    np.testing.assert_array_equal(val,ref[k])
            np.savez_compressed(folder/f"tags{t}.npz",original=tags.real,inland=tags.imag)
            print(seed,t,round(perf_counter()-start,2),flush=True)
    assert events==h["events"]
    write_rows(folder/"stocks.csv",records)
    write_rows(folder/"flows.csv",flows)
    write_rows(folder/"single.csv",singles)
    (folder/"config.json").write_text(json.dumps(dict(seed=seed,config=h["settings"],datum=h["datum"],
          matched=fixed,cell_area=area,events=events,runtime=perf_counter()-start),indent=2))


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("seed",type=int)
    p.add_argument("--out",type=Path,default=ROOT)
    args=p.parse_args()
    run(args.out,args.seed)
