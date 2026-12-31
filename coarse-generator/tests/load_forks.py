"""Recompute selected updates from identical pre-states, without accumulated feedback."""
from dataclasses import replace
from time import perf_counter
import numpy as np
from coarse_world import tectonics as te, epochs
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from load_edges import SITES
from load_metrics import ROOT, history, folder, level


def main():
    t0 = perf_counter()
    g = Grid(512,512)
    cfg = te.Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    w,f = te.initialize(g,2026,cfg)
    _,supply = te.initialize(g,2026,cfg,processes=Processes(evolving_supply=True))
    path = epochs.paths(history("after",2026))
    d = level("after",2026)
    rows,events = [],[]
    for t in range(1,193):
        old,tr = w,{}
        w,b = te.advance(g,old,f,tr)
        if t in (120,121,122,123,155,156,168,169,170):
            name = "facet" if t<=123 else "band"
            opts = supply.processes
        elif t in (175,176,177,178,179,180,181,182,183,192):
            name,opts = "coast",Processes(tapered_rift=True)
        elif t in (185,186,187,188):
            name,opts = "belt",Processes(underthrust=True)
        else:
            name = None
        if name:
            alt = replace(f,processes=opts,ridge_quadrature=supply.ridge_quadrature)
            trace = {}
            branch,other = te.advance(g,old,alt,trace)
            np.testing.assert_array_equal(branch.crust_id,w.crust_id)
            for mode,q,dbg in (("base",w,tr),("branch",branch,trace)):
                owner = dict(belt=1,coast=4,facet=5,band=11)[name]
                e = q.elevation()
                for side,p in enumerate(SITES[name]):
                    pt = tuple((p+(path[t,owner]-path[-1,owner])[::-1])%512)
                    r = dict(t=t,feature=name,variant=mode,side=side,z=pt[0],x=pt[1],
                             height=e[pt],dry=e[pt]>d)
                    r.update({k:getattr(q,k)[pt] for k in ("plate_id","crust_id","birth_source","age_steps",
                              "thickness_m","uplift_m","extension")})
                    r.update({k:dbg[k][pt] for k in ("repair","boundary_type","opening","thickening_m")})
                    rows.append(r)
        f = epochs.reorganize(g,old,w,f,2026,events,24)
    with np.load(folder("after",2026)/"t192.npz") as check:
        np.testing.assert_array_equal(w.elevation(),check["elevation_m"])
    write_rows(ROOT/"forks.csv",rows)
    print("Wall seconds",perf_counter()-t0)


if __name__=="__main__":
    main()
