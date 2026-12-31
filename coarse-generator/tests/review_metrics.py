"""Reuse the M11 distances, M12 window statistics and aligned edge counts."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import uniform_filter, maximum_filter, minimum_filter
from PIL import Image

from coarse_world.connectivity import wrapped_labels
from coarse_world.water import marine_mask
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from load_edges import measures, runs
from load_metrics import relief
from stock_geometry import geography
from stock_atlas import parts


def contacts(w, d):
    dry = w["elevation_m"]>d
    # Face length within a 33-square around every coast sample. A straight
    # axis coast gives 33, a single diagonal up to 66.
    length = sum((dry != np.roll(dry,1,i)).astype(float) for i in (0,1))
    local = np.rint(uniform_filter(length,33,mode="wrap")*33**2)
    counts = local[length>0]
    return dict(coast=length.sum(),dense_faces=length[local>75].sum(),
                density90=np.percentile(counts,90),density50=np.median(counts),
                dense_world=(local>75).mean())


def edges(w,level):
    stats = measures("",w,level)
    r = {}
    for k in ("repeat","ocean_e","land_e","uplift","coast"):
        rows = [s for s in stats if s["measure"]==k and s["lag"]==(2 if k=="repeat" else 1)]
        r[k] = sum(s["count"] for s in rows)
        r[k+"_aligned"] = sum(s["aligned"] for s in rows)
    floor = w["crust_type"]==0
    for key,threshold in (("age_steps",20),("thickness_m",600),("elevation_m",200)):
        count = aligned = 0
        for axis in (0,1):
            field = w[key]
            jump = np.roll(field,1,axis)-field
            both = floor & np.roll(floor,1,axis)
            for sign in (1,-1):
                valid = both & (sign*jump>threshold)
                count += valid.sum()
                aligned += runs(valid,1-axis)
        r[key] = count
        r[key+"_aligned"] = aligned
    return r


def measure(task):
    root,arm,seed = task
    prev = Path("../runs/m12")
    f = (prev if arm in ("footprint","process") else root)/arm/str(seed)
    h = json.loads((f/"history.json").read_text())
    level = json.loads((prev/"process"/str(seed)/"config.json").read_text())["datum"]["30"]
    ref = "process" if arm in ("process","origin","replay") else "footprint"
    base = json.loads((prev/ref/str(seed)/"history.json").read_text())
    def first(key):
        return next((a["step"] for a,b in zip(h["states"], base["states"])
                     if a.get(key,a["velocity_xz"])!=b["velocity_xz"]),None)
    def travel(r):
        v = np.array(r["velocity_xz"])
        a = r["areas"]
        return (np.average(np.linalg.norm(v,axis=1),weights=a),
                np.average(np.linalg.norm(v-np.average(v,axis=0,weights=a),axis=1),weights=a))
    speed,rel = np.mean([travel(r) for r in h["states"][:-1]],axis=0)
    b = np.genfromtxt(f/"budget.csv",delimiter=",",names=True)
    assert len(b)==192
    budget = dict(arm=arm,seed=seed,step=192,datum=level,runtime=h["runtime_s"],speed=speed,relative_speed=rel,
                  first_drive=first("drive"),first_actual=first("velocity_xz"),
                  splits=sum(e["kind"]=="split" for e in h["events"]),
                  tag_error=max(abs(b["original_residual"])),error=max(abs(b["combined_residual"])))
    for key in ("collision","continental_splits","breakup_cells","subducted","subducted_thickness_m",
                "unsupported_thickness_m","ocean_created_m","repair_continental","numerical_continental_loss",
                "repair_continent_m","repair_ocean_m","numerical_continent_m","numerical_ocean_m",
                "lower_deleted_m","original_deleted_m","cap_loss_m"):
        budget[key]=b[key].sum()
    for key in ("original_upper_m","original_lower_m","copy_m","max_lower_m","lower_m"):
        budget[key]=b[key][-1]
    rows,profiles,incidence,matched = [],[],[],[]
    for t in (0,24,96,192):
        with np.load(f/f"t{t}.npz") as data:
            w = dict(data)
        e = w["elevation_m"]
        np.testing.assert_allclose(sum(parts(w).values()),e,atol=1e-8)
        if arm=="replay":
            with np.load(prev/"process"/str(seed)/f"t{t}.npz") as control:
                for k in control.files:
                    np.testing.assert_array_equal(control[k],w[k])
        header = dict(arm=arm,seed=seed,t=t)
        geo,dry,inland,_ = geography(w,level,[8,16,32,48,64])
        if t==0:
            deep = inland>=32
            start = wrapped_labels(dry)
            largest = np.argmax(np.bincount(start.ravel())[1:])+1
            cohort = (start==largest)&deep
            budget["initial_m"]=w["original_m"].sum()
        tag = w["original_m"]+w["buried_original_m"]
        rock = w["crust_type"]==1
        ids = w["crust_id"]
        alive = (ids<ids.size)&deep.ravel()[ids%ids.size]
        group = (ids<ids.size)&cohort.ravel()[ids%ids.size]&dry
        size = np.bincount(wrapped_labels(dry)[group])[1:]
        sea = marine_mask(e,level)
        rows.append(dict(**header,**geo,**contacts(w,level),crust=rock.sum(),wet_rock=(rock&~dry).sum(),
                         wet_ext=(rock&~dry&(w["extension"]>.1)).sum(),exposed=(~rock&dry).sum(),
                         tag=tag.sum(),tag_dry=tag[dry].sum(),tag_sea=tag[sea].sum(),
                         tag_enclosed=tag[~dry&~sea].sum(),upper_wet=w["original_m"][~dry].sum(),
                         ids=alive.sum(),ids_deep=(alive&(inland>=32)).sum(),ids_wet=(alive&~dry).sum(),
                         cohort=cohort.sum(),cohort_dry=group.sum(),cohort_big=size.max(initial=0),
                         cohort_pieces=(size>=100).sum()))
        if t in (0,192):
            if t==192:
                d=np.quantile(e,.7)
                diag=geography(w,d,[8,16,32,48,64])[0]
                matched.append(dict(**header,**diag,**contacts(w,d)))
                incidence.append(dict(**header,**edges(w,level)))
            gain = w["uplift_m"]/.14
            high = (gain>=10000)&dry
            full = minimum_filter(high,9,mode="wrap")
            span = maximum_filter(gain,9,mode="wrap")-minimum_filter(gain,9,mode="wrap")
            profiles.append(dict(**header,**relief(w,level),flat_gain=(full&(span<1000)).sum(),
                                 quiet_low=(dry&~high&(e<level+1000)).sum(),
                                 quiet_middle=(dry&~high&(e>=level+1000)&(e<level+2500)).sum()))
        if t==192 and arm in ("moderate","traction","footprint","axis","origin","shapes","capacity","supply","process","taper"):
            file = (root/("clean" if arm=="traction" else "comparison")/f"{arm}-{seed}-t192.png")
            clean_map(e,level,file)
            with Image.open(file) as img:
                assert img.size==e.shape[::-1] and img.mode=="RGB"
            budget["image"]=str(file.relative_to(root))
        else:
            budget["image"]=""
    return rows,[budget],profiles,incidence,matched


if __name__=="__main__":
    root = Path(sys.argv[1])
    selection = json.loads((root/"selection.json").read_text())
    seeds = selection["pilots"]+selection["holdouts"]
    cases = [(root,arm,s) for arm in ("moderate","footprint","process") for s in seeds]
    cases += [(root,f.parent.parent.name,int(f.parent.name)) for f in sorted(root.glob("*/*/t192.npz"))
              if f.parent.parent.name!="moderate"]
    with ThreadPoolExecutor(4) as pool:
        for name,result in zip(("geography","totals","relief","edges","diagnostic30"),zip(*pool.map(measure,cases))):
            write_rows(root/f"{name}.csv",sum(result,[]))
