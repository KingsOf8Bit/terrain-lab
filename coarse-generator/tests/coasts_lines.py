"""Locate axial trench maxima and test against nearby plate edges."""
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter
from coarse_world.horizon import write_rows

def measure(folder):
    with np.load(folder/"t192.npz") as d:
        p = d["plate_id"]
        depth = -d["trench_m"]
    edge = np.logical_or.reduce([p!=np.roll(p,i,j) for i in (-1,1) for j in (0,1)])
    near = maximum_filter(edge,5,mode="wrap")
    best = dict(length=0)
    for axis in (0,1):
        peak = (depth>1000)&(depth>np.roll(depth,1,1-axis))&(depth>np.roll(depth,-1,1-axis))
        run = peak
        for k in range(1,p.shape[axis]+1):
            if not run.any():
                break
            if k>best["length"]:
                z,x = np.argwhere(run)[0]
                idx = (z-(axis==0)*np.arange(k), x-(axis==1)*np.arange(k))
                best = dict(length=k, axis="zx"[axis],end_z=z,end_x=x,near=near[idx].sum(),
                            mean_depth=depth[idx].mean())
            run = peak & np.roll(run,1,axis)
    return best

if __name__=="__main__":
    root = Path(sys.argv[1])
    rows = [dict(seed=s,arm=a,**measure(root/a/s)) for s in ("1103","2026","7351")
            for a in ("baseline","front","setback","centres") if (root/a/s/"t192.npz").exists()]
    write_rows(root/"lines.csv",rows)
