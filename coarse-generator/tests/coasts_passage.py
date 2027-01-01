"""Test whether the designated marine seed itself is isolated on reduction."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coasts_metrics import reduce4
from coasts_views import ARMS, LABEL, crop, data, panel
from geography_metrics import gateways


def run(root):
    out = root/"analysis"/"2026"
    fig = Figure(figsize=(14,9), layout="constrained")
    axes = fig.subplots(4,5)
    rows = []
    for j,arm in enumerate(ARMS):
        d = data(root,"2026",arm)
        anchor = (163,232)
        seed = np.argwhere(d["seeds"])[0]
        panel(axes[0,j],crop(d["h"],anchor,64),LABEL[j]+"   •   native")
        widths = np.zeros((4,4))
        for z in range(4):
            for x in range(4):
                h = reduce4(d["h"],z,x)
                labels = wrapped_labels(h<=0,diagonal=False)
                main = labels==1+np.bincount(labels.ravel())[1:].argmax()
                _,w,dep = gateways(h,main,4)
                iz,ix = (np.array(anchor)+[z,x])//4
                sz,sx = (seed+[z,x])//4
                widths[z,x] = w[iz,ix]
                rows.append(dict(arm=arm,z=z,x=x,seed_main=main[sz,sx],
                    designated=(labels==labels[sz,sx]).sum(),largest=main.sum(),
                    pocket_main=main[iz,ix],width=w[iz,ix],depth=dep[iz,ix]))
                if (z,x) in ((0,0),(0,3)):
                    ax = axes[1+int(x>0),j]
                    panel(ax,crop(h,(iz,ix),16),f"Shift {z}, {x}   •   {'open' if main[iz,ix] else 'isolated'}")
                    ax.plot(16+sx-ix,16+sz-iz,"o",color="#fc813e",ms=4)
                    ax.plot(16,16,"+",color="white")
        ax = axes[3,j]
        ax.imshow(widths,vmin=0,vmax=15,cmap="Blues")
        for (z,x),v in np.ndenumerate(widths):
            ax.text(x,z,f"{v:.0f}",ha="center",va="center",color="white" if v>8 else "black")
        ax.set_xticks(range(4))
        ax.set_yticks(range(4))
        ax.set_title("Width to main sea (cells)",fontsize=10)
    fig.suptitle("2026   /   Pocket 3 (+) and designated ocean site (orange)   •   4×4 means by shift (z, x)")
    fig.savefig(out/"passage.png",dpi=130)
    write_rows(out/"passage.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]))
