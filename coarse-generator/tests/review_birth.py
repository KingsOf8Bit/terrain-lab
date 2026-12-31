"""Branch at the two M12 dated offshore contacts, in their moving frame."""
from dataclasses import fields, replace
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from coarse_world import epochs, tectonics as te
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from load_edges import SITES


def run(root):
    start = perf_counter()
    g = Grid()
    reference = Path("../runs/m12/process/2026")
    hist = json.loads((reference/"history.json").read_text())
    path = epochs.paths(hist)
    cfg = te.Config(subduction=Subduction(), ocean_arcs=True, reorganize=True)
    opts = Processes(underthrust=True,distributed_rift=True)
    _,f = te.initialize(g,2026,cfg,processes=opts)
    with np.load(reference/"t96.npz") as data:
        w = te.LayeredWorld(step=96,**{k.name:data[k.name] for k in fields(te.LayeredWorld) if k.name!="step"})
    age = f.arcs.mean_age
    for ev in hist["events"]:
        if ev["kind"]=="split" and ev["step"]<=96:
            age = np.append(age,age[ev["parent"]])
    f = replace(f,arcs=replace(f.arcs,mean_age=age),velocity_xz=np.array(hist["states"][96]["velocity_xz"]))
    rows = []
    for t in range(97,193):
        if t in (121,169):
            branch,alt = w,replace(f,processes=replace(opts,mobile_axis=True))
        old,tr = w,{}
        w,_ = te.advance(g,old,f,tr)
        f = epochs.reorganize(g,old,w,f,2026,[],24)
        if 121<=t<=130 or 169<=t<=178:
            prev,trace = branch,{}
            branch,_ = te.advance(g,prev,alt,trace)
            alt = epochs.reorganize(g,prev,branch,alt,2026,[],24)
            name,p = ("facet",5) if t<169 else ("band",11)
            z,x = ((np.array(SITES[name]) + (path[t,p]-path[-1,p])[::-1])%512).T
            for mode,q in (("base",w),("branch",branch)):
                e = q.elevation()
                for j,pt in enumerate(zip(z,x)):
                    rows.append(dict(site=name,t=t,mode=mode,j=j,z=pt[0],x=pt[1],e=e[pt],
                                     h=q.thickness_m[pt],age=q.age_steps[pt],id=q.crust_id[pt],
                                     owner=q.plate_id[pt],changed_owner=(branch.plate_id!=w.plate_id).sum(),
                                     changed_age=(branch.age_steps!=w.age_steps).sum()))
                if t in (121,130,169,178):
                    window = g.index(x[0]+np.arange(-36,37),z[0]+np.arange(-36,37)[:,None])
                    np.savez_compressed(root/f"{name}-{mode}-{t}.npz",e=e[window],age=q.age_steps[window],
                                        h=q.thickness_m[window],owner=q.plate_id[window])
    with np.load(reference/"t192.npz") as check:
        np.testing.assert_array_equal(w.elevation(),check["elevation_m"])
    write_rows(root/"birth.csv",rows)
    print(perf_counter()-start)


if __name__=="__main__":
    run(Path(sys.argv[1]))
