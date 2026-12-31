"""Locate adverse effects on the simulator's raw grid, with periodic crops."""
import json
from pathlib import Path
import sys

from matplotlib.figure import Figure
import numpy as np
from scipy.ndimage import maximum_filter, minimum_filter

from coarse_world.boundaries import REPAIR
from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from coarse_world.water import distance_to_land, marine_mask, widest_routes
from margin_worlds import PLAN, read, straight


def detail(root, seed, arm, t, depth, reason):
    folder = root/arm/str(seed)
    level = json.loads((folder/"history.json").read_text())["datum"]
    w = read(folder,t)
    base = read(Path(PLAN["baseline"])/str(seed),t)["elevation_m"]-level
    h = w["elevation_m"]-level
    change = h-base
    if reason=="gateway":
        wet = marine_mask(base,-depth)
        main = marine_mask(h,-depth)
        lost = wet & (h<=-depth) & ~main
        labels = wrapped_labels(lost,diagonal=False)
        pockets = np.bincount(labels.ravel())[1:]
        area = labels==pockets.argmax()+1
        # Minimum sill on any formerly viable route to the remaining sea.
        # Invert elevation so maximizing route capacity minimizes its high point.
        capacity = np.where(wet,h.max()+1-h,0.)
        _,throats = widest_routes(capacity,main)
        z,x = np.unravel_index(throats[area][0],h.shape)
        mask = lost.copy()
        mask[z,x] = True
        assert h[z,x]>-depth
        count = int(area.sum())
    elif reason=="interior":
        mask = (distance_to_land(base<=0)>=32) & (change>0)
        count = int(mask.sum())
        z,x = np.unravel_index(np.argmax(np.where(mask,change,-1)),h.shape)
    else:
        mask = straight(change,200).any(axis=0)
        # A feature may cross the cut or follow a plate-aligned crustal contact.
        rock = w["crust_type"]
        boundary = maximum_filter(rock,5,mode="wrap")!=minimum_filter(rock,5,mode="wrap")
        count = int((mask & boundary).sum())
        z,x = np.unravel_index(np.argmax(np.where(mask,change,-1)),h.shape)
    assert mask[z,x]
    row = dict(seed=seed,arm=arm,t=t,case=reason,depth=depth,count=count,
               mask_cells=mask.sum(),z=z,x=x,base=base[z,x],new=h[z,x],lift=change[z,x],
               repair_cells=(mask&(w["birth_source"]==REPAIR)).sum(),
               heated_cells=(mask&(w["margin_heat"]>0)).sum())
    return row,(base,h,change,mask)


def main(root):
    # Inspect the two biggest losses of sea access, the largest deep pocket
    # in the passive arm and the two most affected final elevation fields.
    cases = [(61,"worlds",24,0,"gateway"),(2026,"worlds",96,0,"gateway"),
             (1103,"passive",24,250,"gateway"),(137,"passive",192,0,"alignment"),
             (1103,"passive",192,0,"alignment"),(2026,"passive",192,0,"interior")]
    fig = Figure(figsize=(10,15),layout="constrained")
    axes = fig.subplots(len(cases),4)
    rows = []
    for i,case in enumerate(cases):
        row,fields = detail(root,*case)
        rows.append(row)
        off = np.arange(-32,33)
        z,x = row["z"],row["x"]
        crop = (z+off[:,None])%fields[0].shape[0], (x+off)%fields[0].shape[1]
        for j,(ax,a,title) in enumerate(zip(axes[i],fields,("M13",case[1],"Added m","Flagged cells"))):
            style = elevation_style(0) if j<2 else (dict(cmap="magma",vmin=0,vmax=1100)
                                                    if j==2 else dict(cmap="gray",vmin=0,vmax=1))
            im = ax.imshow(a[crop],interpolation="nearest",**style)
            if j==0:
                ax.set_ylabel(f"Seed {case[0]}   t {case[2]}\n(z, x) = {z}, {x}")
            if j==2 and not i:
                fig.colorbar(im,ax=ax,orientation="horizontal",shrink=.9,pad=.04)
            ax.set_xticks([])
            ax.set_yticks([])
            if j==3:
                title = {"gateway":f"Lost route at {case[3]} m","alignment":"Aligned support jumps",
                         "interior":"Raised interior"}[case[-1]]
            ax.set_title(title,fontsize=10)
    write_rows(root/"checks.csv",rows)
    fig.suptitle("Adverse cases   /   65 × 65 cells at the fixed datum")
    fig.savefig(root/"checks.png",dpi=120)


if __name__=="__main__":
    main(Path(sys.argv[1]))
