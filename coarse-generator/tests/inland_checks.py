"""Check the merger on 355 and drainage into the new lake on 9319."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coasts_metrics import reduce4
from coasts_views import crop
from inland_views import load, panel


def run(root):
    fig = Figure(figsize=(11,7),layout="constrained")
    axes = fig.subplots(2,3)
    rows = []
    for i,arm in enumerate(("control","platform")):
        a = load(root/arm/"355",192)
        b = load(root/arm/"9319",192)
        land = wrapped_labels(a["h"]>0)
        # Summits of the three control islands in group 4.
        peaks = [(417,319),(435,310),(450,312)]
        ids = [land[k] for k in peaks]
        assert all(ids)
        panel(axes[i,0],crop(a["h"],(435,310),32),arm.title()+"   •   355 fragments")
        for z,x in peaks:
            axes[i,0].plot(x-310+32,z-435+32,"+",color="white")
        panel(axes[i,1],crop(b["h"],(354,154),48),"9319   •   bed and lakes")
        lake = b["lake_depth_m"]
        z,x = np.where(crop(lake,(354,154),48)>1)
        axes[i,1].scatter(x,z,s=5,marker="s",linewidth=0,color="#3ddcff")
        panel(axes[i,2],crop(b["sediment_m"],(354,154),48),"Sediment   •   0–250 m",
              dict(vmin=0,vmax=250,cmap="inferno"))
        for z in range(4):
            for x in range(4):
                down = wrapped_labels(reduce4(a["h"],z,x)>0)
                bodies = {down[(j+z)//4,(k+x)//4] for j,k in peaks}
                rows.append(dict(arm=arm,z=z,x=x,native=len(set(ids)),reduced=len(bodies-{0})))
    fig.suptitle("M21   /   Tracked summits (+) and lake depths above 1 m (cyan)")
    fig.savefig(root/"changes.png",dpi=136)
    write_rows(root/"fragments.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]))
