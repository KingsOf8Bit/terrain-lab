"""Matched raw field, coastal connectivity and material diagnostics for M14."""
import json
from pathlib import Path
from time import perf_counter
import sys

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, maximum_filter, minimum_filter

from coarse_world.boundaries import BREAKUP, SPREADING, REPAIR
from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coarse_world.water import distance_to_land, marine_mask
from margin_fixture import PLAN, section


def straight(v, threshold):
    """Faces in runs of at least eight like-signed jumps along either axis."""
    result = []
    for axis in (0,1):
        diff = v.astype(float)-np.roll(v,1,axis)
        for sign in (-1,1):
            hit = diff*sign>threshold
            whole = np.logical_and.reduce([np.roll(hit,i,1-axis) for i in range(8)])
            result.append(np.logical_or.reduce([np.roll(whole,-i,1-axis) for i in range(8)]))
    return np.array(result)


def guard(seed,t,name,w,base,candidate):
    source = w["birth_source"]
    c = w["crust_type"] == 1
    change = candidate-base
    assert change.min()>=0
    sea = marine_mask(base,0)
    other = marine_mask(candidate,0)
    gained = (base<=0)&(candidate>0)
    r = dict(seed=seed,t=t,arm=name,dry=(candidate>0).mean(),marine=other.mean(),
             enclosed=((candidate<=0)&~other).mean(),gained=gained.sum(),
             flooded=((candidate<=0)&(base>0)).sum(),max_change=change.max())
    for depth in (0,250,1000):
        a = sea if not depth else marine_mask(base,-depth)
        b = other if not depth else marine_mask(candidate,-depth)
        cut = a & ~b & (candidate<=-depth)
        sizes = np.bincount(wrapped_labels(cut,diagonal=False).ravel())[1:]
        r[f"isolated{depth}"] = cut.sum()
        r[f"largest{depth}"] = sizes.max(initial=0)
    for label,field,alt,threshold in (("coast",base>0,candidate>0,0),("jump",base,candidate,200),
                                      ("cliff",base,candidate,500)):
        before = straight(field,threshold)
        after = straight(alt,threshold)
        r.update({label:after.sum(),label+"_new":(after&~before).sum()})
    r["aligned_support200"] = straight(change,200).sum()
    # Distance from every wet centre, including disconnected lakes.
    interior = distance_to_land(base<=0)>=32
    shallow = (base<=0)&(base>=-250)
    r.update(shallow=shallow.sum(), shallow_ocean=(shallow&~c).sum(),
             shallow_stretched=(shallow&c&(w["extension"]>.1)).sum())
    # Compare each sample to its four neighbors to detect loss of local relief.
    contrast = change - sum(np.roll(change,i,j) for i in (-1,1) for j in (0,1))/4
    plain = (c & (w["extension"]==0) & (source!=REPAIR) & (base<=0) & (base>=-250))
    for label,mask in (("trench",w["trench_m"]<0),("ridge",(source==SPREADING)&(w["age_steps"]<=2)),
                       ("repair",source==REPAIR),("plain",plain),("ocean",~c),("interior",interior)):
        a = change[mask]
        r.update({label+"_n":len(a),label+"_over50":(a>50).sum(),
                  label+"_max":a.max(initial=0),label+"_mean":a.mean() if len(a) else 0,
                  label+"_contrast_max":np.abs(contrast[mask]).max(initial=0)})
    return r


def read(folder,t):
    with np.load(folder/f"t{t}.npz") as data:
        return dict(data)


def audit(root,seed):
    original = Path(PLAN["baseline"])/str(seed)
    reference = json.loads((original/"history.json").read_text())
    level = reference["datum"]
    arms = ("worlds","passive")
    checks,guards,images = [],[],[]
    for arm in arms:
        f = root/arm/str(seed)
        h = json.loads((f/"history.json").read_text())
        for k in ("states","events","settings","options","datum","pitch","turn","dt","snapshots"):
            assert reference[k]==h[k], (seed,k)
        assert (f/"budget.csv").read_bytes()==(original/"budget.csv").read_bytes()
        for t in h["snapshots"]:
            old = read(original,t)
            w = read(f,t)
            keys = sorted(set(old)-{"elevation_m","depth_m"})
            for key in keys:
                np.testing.assert_array_equal(old[key],w[key])
            np.testing.assert_array_equal(w["margin_support_m"]+old["elevation_m"],w["elevation_m"])
            np.testing.assert_array_equal(w["depth_m"],np.maximum(0,level-w["elevation_m"]))
            assert not w["margin_heat"][(w["crust_type"]==0)|(w["birth_source"]==REPAIR)].any()
            checks.append(dict(seed=seed,arm=arm,t=t,identical=len(keys),same_budget=True,
                               motion_match=True,datum=level,runtime=h["runtime_s"],
                               confirmed=(w["last_rupture"]>0).sum(),mixed=(w["last_rupture"]==-1).sum()))
            if t in (24,96,192):
                base = old["elevation_m"]-level
                if arm==arms[0]:
                    guards.append(guard(seed,t,"baseline",w,base,base))
                guards.append(guard(seed,t,arm,w,base,w["elevation_m"]-level))
    for arm,e in (("baseline",old["elevation_m"]),("passive",w["elevation_m"])):
        path = root/("clean" if arm=="passive" else "baseline-maps")/f"{arm}-{seed}-t192.png"
        clean_map(e,level,path)
        other = original if arm=="baseline" else root/"passive"/str(seed)
        with Image.open(path) as a,Image.open(other/"t192.png") as b:
            assert a.size==(512,512) and a.mode=="RGB"
            np.testing.assert_array_equal(np.asarray(a),np.asarray(b))
        images.append(dict(arm=arm,seed=seed,t=192,datum_m=level,cut_x=0,cut_z=0,
                           image=str(path.relative_to(root))))
    return checks,guards,images,w,base,level


def rays(seed,w,base,level):
    """One locally outward ray per surviving old breakup cell, no height tuning."""
    c = w["crust_type"]==1
    src,owner,age = w["birth_source"],w["plate_id"],w["age_steps"]
    h = w["elevation_m"]-level
    remote = maximum_filter(owner,17,mode="wrap")==minimum_filter(owner,17,mode="wrap")
    disturbed = (w["belt_m"]>0)|(w["arc_m"]>0)|(w["trench_m"]<0)|(w["thickening_m"]>=100)
    anchor = (src==BREAKUP)&(age>=24)&remote&~disturbed
    sea = marine_mask(base,0)
    # Choose closest of eight directions to the local decreasing rock gradient.
    # Smooth only to estimate the normal, never to sample heights.
    gz = gaussian_filter(c.astype(float),3,order=(1,0),mode="wrap")
    gx = gaussian_filter(c.astype(float),3,order=(0,1),mode="wrap")
    dirs = [(z,x) for z in (-1,0,1) for x in (-1,0,1) if z or x]
    nz,nx = c.shape
    o = np.arange(-28,9)
    k = 28
    rows = []
    exclusions = dict(seed=seed,breakup=(src==BREAKUP).sum(),old_remote=anchor.sum(),
                      unresolved=0,submerged=0,now_emerged=0,disturbed=0,nonmarine=0,short=0,qualified=0)
    for z,x in zip(*np.where(anchor)):
        dz,dx = min(dirs,key=lambda d:(gz[z,x]*d[0]+gx[z,x]*d[1])/np.hypot(*d))
        pos = (z+o*dz)%nz,(x+o*dx)%nx
        at = pos[0][k-1],pos[1][k-1]
        if (not c[pos][k-4:k].all() or not np.isin(src[pos][k:k+4],[BREAKUP,SPREADING]).all()
                or w["last_rupture"][at] != 192-age[z,x] or w["extension"][at]<.1):
            exclusions["unresolved"]+=1
            continue
        start = np.flatnonzero(base[pos][:k]>0)
        if not start.size:
            exclusions["submerged"]+=1
            exclusions["now_emerged"]+=int((h[pos][:k]>0).any())
            continue
        j = start[-1]
        line = slice(j,k+4)
        if ((owner[pos][line]!=owner[z,x]).any() or disturbed[pos][line].any()
                or (src[pos][line]==REPAIR).any() or not c[pos][j:k].all()):
            exclusions["disturbed"]+=1
            continue
        if not sea[pos][k]:
            exclusions["nonmarine"]+=1
            continue
        # Follow the first shore outwards from the identical dry origin.
        scale = np.hypot(dz,dx)
        before,after = [section(o[j:]*scale,a[pos][j:]) for a in (base,h)]
        if before is None or not np.isfinite(before["deep"]):
            exclusions["short"]+=1
            continue
        if after is None:
            after = dict.fromkeys(before,np.nan)
        exclusions["qualified"]+=1
        row = dict(seed=seed,z=z,x=x,dz=dz,dx=dx,start=o[j],age=age[z,x],
                   id=w["crust_id"][at],strain=w["extension"][at],thickness=w["thickness_m"][at],
                   edge_delta=w["margin_support_m"][at],gain=w["uplift_m"][at],
                   shore_delta=w["margin_support_m"][pos][j],origin_h=base[pos][j],
                   old_break_depth=-base[z,x],new_break_depth=-h[z,x],
                   old_floor_depth=-base[pos][k+3],new_floor_depth=-h[pos][k+3],
                   old_before_floor=int(before["shore"]+before["deep"]<0),
                   **{"old_"+key:v for key,v in before.items()},**{"new_"+key:v for key,v in after.items()})
        rows.append(row)
    return exclusions,rows


if __name__=="__main__":
    start = perf_counter()
    root = Path(sys.argv[1])
    tables = {key:[] for key in ("matches","guard","maps","screen","rays")}
    for seed in PLAN["seeds"]:
        checks,guards,images,w,base,d = audit(root,seed)
        counts,profiles = rays(seed,w,base,d)
        print(counts,flush=True)
        for table,rows in zip(tables.values(),(checks,guards,images,[counts],profiles)):
            table.extend(rows)
    for name,rows in tables.items():
        if rows:
            write_rows(root/f"{name}.csv",rows)
    print("Analysis seconds",perf_counter()-start)
