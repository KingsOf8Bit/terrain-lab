"""Summaries include exhausted IDs and samples with censored tracks."""
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from coarse_world.connectivity import wrapped_labels
from coarse_world.epochs import paths
from coarse_world.horizon import CAUSES, write_rows

ROOT=Path("../runs/m9")


def spans(present):
    switches = np.flatnonzero(np.diff(np.r_[0,present,0]))
    return switches.reshape(-1,2)


def contacts(history, path):
    states = history["states"]
    sets=[set(map(tuple,row["contacts"])) for row in states]
    out=[]
    for a,b in sorted(set.union(*sets)):
        for start, stop in spans([int((a,b) in pairs) for pairs in sets]):
            end=stop-1
            offset=path[start:end+1,a]-path[start:end+1,b]
            net=np.linalg.norm(offset[-1]-offset[0])
            travel=np.linalg.norm(np.diff(offset,axis=0),axis=1).sum()
            out.append(dict(a=a,b=b,start=start,last=end,states=stop-start,
                            left_censored=start==0,right_censored=stop==len(states),
                            net_relative=net,travel_relative=travel))
    return out


def stats(folder, plan):
    history=json.loads((folder/"history.json").read_text())
    tag=dict(seed=history["seed"],mode=history["mode"])
    states=history["states"]
    path=paths(history)
    contact=contacts(history,path)
    write_rows(folder/"adjacency.csv",contact)
    budgets=list(csv.DictReader((folder/"budget.csv").open()))
    events=np.load(folder/"events.npz")
    lost=events["loss"]
    born=events["birth"]
    order=lost[:,0].argsort()
    ids=lost[order,0]
    assert np.all(np.diff(ids)>0)
    lives=[]
    for p in range(len(states[-1]["areas"])):
        observations=[(i,r["areas"][p]) for i,r in enumerate(states) if p<len(r["areas"]) and r["areas"][p]]
        birth,n=observations[0]
        last,m=observations[-1]
        split=next((e for e in history["events"] if e.get("daughter")==p),{})
        outgoing=[e for e in history["events"] if e["kind"]=="split" and e["parent"]==p]
        gaps=born[born[:,1]==p,2]
        sinks=lost[lost[:,2]==p]
        residual=(n+len(gaps)-len(sinks)-sum(e["cells"] for e in outgoing)-states[-1]["areas"][p])
        assert residual==0
        gone=last<len(states)-1
        lives.append(dict(**tag,plate=p,parent=split.get("parent"),birth=birth,birth_cells=n,
                    peak=max(a for t,a in observations),last_seen=last,observed_steps=last-birth,
                    end_cells=states[-1]["areas"][p],empty_since=last+1 if gone else None,
                    formal_retirement=False,gap_samples=len(gaps),repair_samples=int((gaps==3).sum()),
                    transferred=sum(e["cells"] for e in outgoing),residual=residual,
                    **{k:int((sinks[:,3]==i).sum()) for i,k in enumerate(CAUSES[1:],1)},
                    final_losses=np.bincount(sinks[sinks[:,6]==last+1,3],minlength=5).tolist() if gone else []))
    start=dict(np.load(folder/"t0.npz"))
    cohort=dict(np.load(folder/"t24.npz"))
    exposure=(cohort["arc_m"]>0)|(cohort["belt_m"]>0)
    groups=dict(inherited=cohort["seed_province"]==3, shortened=cohort["uplift_m"]>0,
                deformed=cohort["deformation_age"]==0,volcanic_exposure=exposure,
                young_floor=np.isin(cohort["birth_source"],[1,2]),
                daughter8=cohort["plate_id"]==8,repair=cohort["birth_source"]==3)
    memory=[]
    results=[]
    for t in plan["checkpoints"]:
        if t>history["duration"]:
            break
        w=dict(np.load(folder/f"t{t}.npz"))
        p=w["plate_id"]
        size=p.size
        original=w["birth_step"]==0
        origin=w["crust_id"][original]
        root=start["plate_id"].ravel()[origin]
        widths=np.sqrt(np.asarray(states[0]["areas"])[root])
        pos=path[t,p[original]]
        z,x=np.where(original)
        np.testing.assert_array_equal((origin%p.shape[1]+pos[:,0])%p.shape[1],x)
        np.testing.assert_array_equal((origin//p.shape[1]+pos[:,1])%p.shape[0],z)
        np.testing.assert_array_equal(start["age_steps"].ravel()[origin]+t,w["age_steps"][original])
        drift=np.array([r["drift_xz"] for r in states[1:t+1]]).reshape(-1,2).sum(axis=0)
        net=np.linalg.norm(pos,axis=1)
        travel=np.linalg.norm(np.diff(path[:t+1],axis=0),axis=2).sum(axis=0)[p[original]]
        relative=[]
        for i,row in enumerate(states[:t]):
            v=np.asarray(row["velocity_xz"])
            relative.extend(np.linalg.norm(v[a]-v[b]) for a,b in row["contacts"])
        fragments=[]
        separate=np.zeros_like(p,dtype=bool)
        for k in np.unique(p):
            labels=wrapped_labels(p==k)
            areas=np.bincount(labels.ravel())[1:]
            fragments.extend(sorted(areas)[:-1])
            separate |= (labels>0) & (labels!=areas.argmax()+1)
        pairs=[r for r in contact if r["start"]<=t]
        dead=lost[(lost[:,0]<size)&(lost[:,6]<=t)]
        assert len(dead)+len(origin)==size
        trace=history["states"][t]
        cells=np.array(trace["areas"])
        gain=w["uplift_m"]/.14
        row=dict(**tag,t=t,active=(cells>0).sum(),allocated=len(cells),
             adjacencies=len(trace["contacts"]),persistent_new=sum(r["start"]>0 and r["start"]+3<=min(t,r["last"]) for r in pairs),
             flicker=sum(r["states"]==1 and 0<r["start"]<t for r in pairs),
             persistent_lost=sum(r["last"]+4<=t and not any(q["a"]==r["a"] and q["b"]==r["b"]
                      and r["last"]<q["start"]<=r["last"]+4 for q in pairs) for r in pairs),
             extra_fragments=len(fragments),tiny=sum(n<=8 for n in fragments),fragment_cells=sum(fragments),
             fragment_repairs=int(((w["birth_source"]==3)&separate).sum()),
             fragment_floor=int((np.isin(w["birth_source"],[1,2])&separate).sum()),
             repair_ocean=int(((w["birth_source"]==3)&(w["crust_type"]==0)).sum()),
             same_owner=(p==start["plate_id"]).mean(),age_correlation=np.corrcoef(
                 start["age_steps"].ravel(),w["age_steps"].ravel())[0,1],
             survival=original.mean(),continent_original=float(w["crust_type"][original].sum()/start["crust_type"].sum()),
             net=net.mean(),travel=travel.mean(),drift_x=drift[0],drift_z=drift[1],
             drift_removed=np.linalg.norm(pos-drift,axis=1).mean(),
             neighbour_relative_speed=np.mean(relative) if relative else 0,
             net_width=net.mean()/p.shape[1],net_height=net.mean()/p.shape[0],
             net_plate=np.mean(net/widths),travel_plate=np.mean(travel/widths),
             continental=w["crust_type"].mean(),max_height=w["elevation_m"].max(),
             above_scale=(w["elevation_m"]>6000).sum(),hard_cap=(w["thickness_m"]>=65000).sum(),
             relative_cap=(abs(.55*(w["thickness_m"]-gain)-gain)<1).sum(),
             **{f"original_{k}":int((dead[:,3]==i).sum()) for i,k in enumerate(CAUSES[1:],1)})
        results.append(row)
        if t<24:
            continue
        common,a,b=np.intersect1d(cohort["crust_id"],w["crust_id"],assume_unique=True,return_indices=True)
        np.testing.assert_array_equal(w["seed_province"].ravel()[b],cohort["seed_province"].ravel()[a])
        np.testing.assert_array_equal(w["age_steps"].ravel()[b],cohort["age_steps"].ravel()[a]+t-24)
        for key,g in groups.items():
            if not g.any():
                continue
            sel=g.ravel()[a]
            j=b[sel]
            changed=w["deformation_age"].ravel()[j]
            before=cohort["deformation_age"].ravel()[a[sel]]
            cohort_ids=cohort["crust_id"][g]
            gone=lost[(lost[:,6]<=t)&(lost[:,6]>24)]
            sinks=gone[np.isin(gone[:,0],cohort_ids,kind="sort"),3]
            assert len(j)+len(sinks)==g.sum()
            memory.append(dict(**tag,t=t,cohort=key,initial=int(g.sum()),survive=len(j),
                    changed_owner=int((w["plate_id"].ravel()[j]!=cohort["plate_id"].ravel()[a[sel]]).sum()),
                    deformed_since=int(((changed>=0)&((before<0)|(changed<before+t-24))).sum()),
                    active_exposure=int(((w["belt_m"]+w["arc_m"]).ravel()[j]>0).sum()),
                    inactive_uplift=int(((w["uplift_m"].ravel()[j]>0)&(changed>0)).sum()),
                    **{k:int((sinks==i).sum()) for i,k in enumerate(CAUSES[1:],1)}))
    totals={k:sum(float(b[k]) for b in budgets) for k in budgets[0] if k not in
            ("step","sum_thickness_m","continental_cells","cap_cells","relative_cap_cells")}
    ledger=dict(**tag,**totals,start_m=start["thickness_m"].sum(),end_m=w["thickness_m"].sum(),
                max_error_m=max(abs(float(b["residual_m"])) for b in budgets),
                ocean_created_m_check=totals["created_thickness_m"]-totals["repair_thickness_m"],
                runtime_s=history["runtime_s"])
    return results,lives,memory,ledger


if __name__=="__main__":
    begin=perf_counter()
    plan=json.loads((ROOT/"plan.json").read_text())
    data=[stats(p.parent,plan) for p in sorted(ROOT.glob("*/seed-*/history.json"))]
    assert len(data)==17
    for i,name in enumerate(["motion","lifetimes","memory"]):
        write_rows(ROOT/f"{name}.csv",[r for batch in data for r in batch[i]])
    write_rows(ROOT/"balance.csv",[batch[3] for batch in data])
    print("Metrics seconds",perf_counter()-begin)
