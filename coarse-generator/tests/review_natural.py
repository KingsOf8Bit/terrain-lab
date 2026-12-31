"""Screen pre-existing crust bodies for substantial dry contact on original IDs."""
from pathlib import Path
import json
import sys
import numpy as np
from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows


def screen(root):
    rows = []
    for f in sorted((root/"moderate").glob("*/t0.npz")):
        level = json.loads((f.parent/"config.json").read_text())["datum"]
        initial = wrapped_labels(np.load(f)["crust_type"]==1)
        sizes = np.bincount(initial.ravel())
        groups = np.flatnonzero(sizes>=500)
        groups = groups[groups>0]
        for t in (24,96,192):
            w = np.load(f.parent/f"t{t}.npz")
            ids = w["crust_id"]
            origin = np.where(ids<ids.size,initial.ravel()[ids%ids.size],0)
            dry = wrapped_labels(w["elevation_m"]>level)
            for a in groups:
                count = np.bincount(dry[origin==a])
                for i in np.flatnonzero(count>=50):
                    if not i:
                        continue
                    for b in groups[sizes[groups]>sizes[a]]:
                        host = ((origin==b)&(dry==i)).sum()
                        if host>=200:
                            rows.append(dict(seed=f.parent.name,t=t,source=a,n=sizes[a],host=b,m=sizes[b],
                                             source_ids=count[i],host_ids=host))
    write_rows(root/"contacts.csv",rows)


def follow(root,arm,seed,a,b):
    from dataclasses import replace
    from time import perf_counter
    from coarse_world import epochs, tectonics as te
    from coarse_world.grid import Grid
    from coarse_world.resistance import respond
    from coarse_world.shortening import Processes
    from coarse_world.subduction import Subduction
    start = perf_counter()
    f = root/arm/str(seed)
    h = json.loads((f/"history.json").read_text())
    g = Grid()
    w,drive = te.initialize(g,seed,te.Config(subduction=Subduction(),ocean_arcs=True,reorganize=True),
                            processes=Processes(**h["options"]))
    bodies = wrapped_labels(w.crust_type==1)
    start_mask = bodies==a if a else w.elevation()>h["datum"]
    w = replace(w, original_m=w.original_m*start_mask)
    initial = w.original_m.sum()
    rows = []
    deleted = 0.
    for t in range(193):
        if t:
            old,tr=w,{}
            motion = respond(g,old,drive,h["args"]["drag"])
            assert motion.velocity_xz.tolist()==h["states"][t-1]["velocity_xz"]
            w,budget = te.advance(g,old,motion,tr)
            drive = epochs.reorganize(g,old,w,drive,seed,[],24,realized=motion.velocity_xz,sustained=arm=="traction")
            deleted += budget["original_deleted_m"]
        if t in (0,24,96,192):
            with np.load(f/f"t{t}.npz") as check:
                for key in ("crust_id","thickness_m","plate_id","buried_m"):
                    np.testing.assert_array_equal(check[key],getattr(w,key))
        ids = w.crust_id
        origin = np.where(ids<ids.size,bodies.ravel()[ids%ids.size],0)
        source,host = origin==a,origin==b
        tag = w.original_m+w.buried_original_m
        assert abs(tag.sum()+deleted-initial)<.001
        if not a:
            if t in (0,24,96,192):
                from coarse_world.water import marine_mask
                e = w.elevation()
                dry = e>h["datum"]
                sea = marine_mask(e,h["datum"])
                rows.append(dict(t=t,initial=initial,deleted=deleted,residual=tag.sum()+deleted-initial,
                                 **{k+"_"+j:field[mask].sum()
                                    for k,field in (("upper",w.original_m),("lower",w.buried_original_m))
                                    for j,mask in (("dry",dry),("marine",sea),("enclosed",~dry&~sea))},
                                 runtime=perf_counter()-start))
            continue
        def attached(mask):
            labels = wrapped_labels(mask)
            counts = np.bincount(labels[host],minlength=labels.max()+1)
            links = (counts[labels]>=200)&mask
            return int((links&source).sum()),tag[links].sum()
        dry,joined = attached(w.elevation()>h["datum"])
        crust,connected = attached(w.crust_type==1)
        direct = sum((source&np.roll(host,j,i)).sum() for j in (-1,1) for i in (0,1))
        rows.append(dict(t=t,source=a,host=b,survive=source.sum(),dry=dry,rock=crust,direct=direct,
                         initial=initial,upper=w.original_m.sum(),lower=w.buried_original_m.sum(),
                         host_upper=w.original_m[host].sum(),host_lower=w.buried_original_m[host].sum(),
                         connected_dry=joined,connected_rock=connected,deleted=deleted,
                         residual=tag.sum()+deleted-initial,runtime=perf_counter()-start))
    name = f"tag-{seed}-{a}-{b}" if arm=="moderate" else f"{arm}-tag-{seed}-{a}-{b}"
    write_rows(root/f"{name}.csv",rows)


if __name__=="__main__":
    root = Path(sys.argv[1])
    if len(sys.argv)==2:
        screen(root)
    else:
        follow(root,sys.argv[2],*map(int,sys.argv[3:]))
