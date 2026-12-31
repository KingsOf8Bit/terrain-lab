"""Comparable cuts from numerical exports, and transects at fixed coordinates."""
import csv

import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from load_metrics import PILOT, HOLD, BASE, ROOT, folder, level

SILHOUETTE = ListedColormap(["#17395a","#f4daae"])


def panels(name,seeds,columns,shift=(0,0),terrain=False):
    fig = Figure(figsize=(3.7*len(columns),3.9*len(seeds)),layout="constrained")
    axes = fig.subplots(len(seeds),len(columns))
    for seed,group in zip(seeds,axes):
        for ax,(arm,t,view) in zip(group,columns):
            with np.load(folder(arm,seed)/f"t{t}.npz") as data:
                e = np.roll(data["elevation_m"],shift,(0,1))
            d = level(arm,seed)
            if view=="matched":
                d = np.quantile(e,.70)
            if view.startswith("start"):
                with np.load(folder(arm,seed)/"t0.npz") as data:
                    d = np.quantile(data["elevation_m"],1-int(view[-2:])/100)
            if terrain:
                ax.imshow(e-d,interpolation="nearest",**elevation_style(0))
            else:
                ax.imshow(e>d,interpolation="nearest",cmap=SILHOUETTE)
            ax.set_axis_off()
            ax.set_title(f"{seed}   {arm} {view}   t={t}   {(e>d).mean():.1%}",fontsize=10)
    fig.suptitle(f"{name}     •     wrapped shift (z,x) {shift}")
    fig.savefig(ROOT/f"{name}.png",dpi=150)


def profiles():
    rows = []
    fig = Figure(figsize=(15,9),layout="constrained")
    axes = fig.subplots(3,3)
    for i,seed in enumerate(PILOT):
        with (BASE/f"profiles-{seed}.csv").open() as source:
            coords = list(csv.DictReader(source))
        for j,arm in enumerate(("after","process","broad")):
            ax = axes[i,j]
            d = level(arm,seed)
            with np.load(folder(arm,seed)/"t192.npz") as data:
                w = dict(data)
            part = []
            for c in coords:
                z,x = int(c["z"]),int(c["x"])
                row = dict(arm=arm,seed=seed,direction=c["direction"],offset=int(c["offset"]),z=z,x=x,
                           surface=w["elevation_m"][z,x]-d,added=w["thickening_m"][z,x],
                           uplift=w["uplift_m"][z,x],retained=w["uplift_m"][z,x]/.14,
                           owner=w["plate_id"][z,x],thickness=w["thickness_m"][z,x],
                           buried=w["buried_m"][z,x] if "buried_m" in w else None)
                rows.append(row)
                if c["direction"]=="across":
                    part.append(row)
            for k,color in (("surface","#234861"),("uplift","#cc6525"),("added","#418459")):
                ax.plot([p["offset"] for p in part],[p[k] if k!="added" else .14*p[k] for p in part],
                        label=k if k!="added" else "new × 0.14",color=color)
            ax.axhline(0,color="black",lw=.5)
            ax.set_ylim(-5500,5500)
            ax.set_title(f"{seed}   {arm}")
    axes[0,0].legend(fontsize=8)
    fig.suptitle("M10 cross sections at the same coordinates    •    metres    •    belt positions can change with motion")
    fig.savefig(ROOT/"profiles.png",dpi=135)
    write_rows(ROOT/"profiles.csv",rows)


if __name__=="__main__":
    def ends(*names):
        return [(a,192,"") for a in names]
    cols = ends("after","process","cluster-old","cluster","footprint")
    panels("fixed",PILOT,cols)
    panels("cuts",PILOT,cols,(256,256))
    panels("holdout",HOLD,[(a,t,"") for a in ("process","footprint") for t in (0,192)])
    panels("history",PILOT,[(a,t,"") for a in ("process","cluster") for t in (0,24,96,192)])
    panels("calibration",PILOT,ends("process")+[("process",192,k) for k in ("start35","start40")]+ends("footprint"))
    panels("diagnostic",PILOT,[(a,192,"matched") for a,_,_ in cols],(110,90))
    panels("relief",PILOT,ends("after","process","broad","footprint"),terrain=True)
    panels("terrain-cuts",PILOT,cols,(256,256),True)
    panels("holdout-cuts",HOLD,ends("process","footprint"),(256,256),True)
    profiles()
    from PIL import Image
    for group,names in enumerate([("fixed","cuts","diagnostic","holdout"),("relief","terrain-cuts","edges","profiles"),
                                  ("early","basins","history","holdout-cuts")]):
        page = Image.new("RGB",(1440,1000),"white")
        for i,name in enumerate(names):
            with Image.open(ROOT/(name+".png")) as im:
                im.thumbnail((720,500))
                page.paste(im,(i%2*720,i//2*500))
        page.save(ROOT/f"review{group}.png")
