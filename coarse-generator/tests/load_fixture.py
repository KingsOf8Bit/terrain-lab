"""Matched planar closure and stopped versus sustained opening."""
from dataclasses import replace
from load_world import ROOT

import numpy as np

from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.shortening import Processes
from coarse_world.tectonics import advance, controlled_rift, layered


def strip(collision, changed, stop=None, grid=Grid(320,24)):
    w,f = controlled_rift(grid)
    w.thickness_m[w.crust_type==1] = 38000
    if collision:
        f = replace(f,velocity_xz=np.array([[1,0],[0,0]]))
    if changed:
        f = replace(f,processes=Processes(underthrust=collision,distributed_rift=not collision))
        if collision:
            w = layered(w)
    initial = w.thickness_m[w.crust_type==1].sum()
    rows = []
    rejected = 0.
    for t in range(1,49 if collision else 25):
        motion = replace(f,velocity_xz=np.zeros((2,2),int)) if stop and t>stop else f
        w,b = advance(grid,w,motion)
        rejected += b["cap_loss_m"]
        upper = w.thickness_m[w.crust_type==1].sum()
        lower = b.get("lower_m",0.)
        assert not b["numerical_fills"]+b["numerical_removals"]
        assert abs(initial-upper-lower-rejected)<.001
        width = np.abs(grid.displacement(np.arange(grid.nx),0)[0])<grid.nx//6
        rows.append(dict(case="closure" if collision else ("stop" if stop else "open"),
                         changed=changed,t=t,upper=upper,lower=lower,loss=rejected,
                         incoming=b["collision_thickness_m"],placed=b["redistributed_thickness_m"],
                         max_h=w.thickness_m.max(),cells=w.crust_type.sum(),
                         wet_width=(w.elevation()[:,width]<=0).sum()/grid.nz,
                         breakups=b["breakup_cells"],strain=w.extension.max()))
    return rows


if __name__=="__main__":
    rows = []
    for close,stop in ((True,None),(False,2),(False,None)):
        for changed in (False,True):
            block = strip(close,changed,stop)
            print(block[-1],next((r["t"] for r in block if r["breakups"]),None))
            rows.extend(block)
    write_rows(ROOT/"fixtures.csv",rows)
