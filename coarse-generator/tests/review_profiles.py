"""Material-relative relief, assembly shapes and raw field comparisons."""
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure
from scipy.ndimage import maximum_filter, minimum_filter

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows


def geometry(arm, seed, t, mask):
    labels = wrapped_labels(mask)
    size = np.bincount(labels.ravel())
    for i in np.argsort(-size):
        if i==0 or size[i]<1024:
            continue
        component = labels==i
        faces = sum((component!=np.roll(component,1,j)).sum() for j in (0,1))
        yield dict(arm=arm,seed=seed,t=t,cells=size[i],perimeter=faces,
                   compactness=4*np.pi*size[i]/faces**2)


def aligned(w):
    ids = w["crust_id"]
    keep = ids<ids.size
    def material(a):
        result = np.full(ids.size,np.nan)
        result[ids[keep]] = a[keep]
        return result
    h = w["elevation_m"]
    span = maximum_filter(h,9,mode="wrap")-minimum_filter(h,9,mode="wrap")
    return {key:material(v) for key,v in dict(gain=w["uplift_m"]/.14,rate=w["thickening_m"],
        h=h,span=span,base=w["thickness_m"]-w["uplift_m"]/.14,belt=w["belt_m"]).items()}


def profiles(root):
    shapes,materials = [],[]
    for seed in (61,137,2026):
        pair = []
        for arm in ("moderate","capacity","shapes"):
            folder = root/arm/str(seed)
            level = json.loads((folder/"config.json").read_text())["datum"]
            for t in (0,192):
                with np.load(folder/f"t{t}.npz") as w:
                    shapes.extend(geometry(arm,seed,t,w["elevation_m"]>level))
                    if t and arm!="shapes":
                        pair.append(aligned(w))
        a,b=pair
        match = (a["gain"]>=10000)&(b["gain"]>=10000)&(a["h"]>level)&(b["h"]>level)
        for arm,p in zip(("moderate","capacity"),pair):
            materials.append(dict(arm=arm,seed=seed,n=match.sum(),active=(p["rate"][match]>=100).sum(),
                middle=((p["h"][match]-level>=1000)&(p["h"][match]-level<2500)).sum(),
                moderate=((p["span"][match]>=200)&(p["span"][match]<800)).sum(),
                **{key:np.median(values[match]) for key,values in p.items()}))
    write_rows(root/"shapes.csv",shapes)
    write_rows(root/"material.csv",materials)


def show(root):
    fig = Figure(figsize=(12,7),layout="constrained")
    for ax,name in zip(fig.subplots(2,2).flat,("B","B-shift","B-retain","B-both")):
        rows = np.genfromtxt(root/"cases"/name/"ledger.csv",names=True,delimiter=",")
        for t in (6,34,48):
            r = rows[rows["t"]==t]
            ax.plot(r["inland"],r["active"],label=f"forcing at {t}")
        ax.plot(r["inland"],r["elevation"]-rows[rows["t"]==0]["elevation"],"k--",label="residual at 48")
        ax.set(xlim=(0,55),ylim=(-50,2000),title=name,xlabel="Original host column",ylabel="Metres")
        ax.legend(fontsize=8)
    fig.savefig(root/"host.png",dpi=120)
    fig = Figure(figsize=(11,10),layout="constrained")
    for axes,arm in zip(fig.subplots(4,3),("replay","origin","moderate","axis")):
        with np.load(root/arm/"2026/t192.npz") as w:
            for ax,(k,lo,hi) in zip(axes,(("age_steps",0,150),("thickness_m",5900,8100),
                                         ("elevation_m",-5200,-2000))):
                ax.imshow(w[k][382:484,70:272],vmin=lo,vmax=hi,interpolation="nearest")
                ax.set_title(f"{arm}   {k}")
                ax.axis("off")
    fig.savefig(root/"offshore.png",dpi=130)



def histories(root):
    rows,images = [],[]
    for folder in sorted((root/"traction").glob("*/")):
        seed = int(folder.name)
        d = json.loads((folder/"metadata.json").read_text())["sea_level_m"]
        file = root/"clean"/f"traction-{seed}-t192.png"
        assert (folder/"t192.png").read_bytes()==file.read_bytes()
        images.append(dict(seed=seed,variant="traction",time=192,datum_m=d,cut_x=0,cut_z=0,
                           file=str(file.relative_to(root))))
        with np.load(folder/"t192.npz") as w:
            dry = w["elevation_m"]>d
            labels = wrapped_labels(dry)
            sizes = np.bincount(labels.ravel())
            gain = w["uplift_m"]/.14
            age = w["deformation_age"]
            ext = w["extension"]
            for rank,i in enumerate(np.argsort(-sizes[1:])[:5]+1,1):
                on = labels==i
                high = gain>=10000
                rows.append(dict(seed=seed,rank=rank,cells=on.sum(),high=high[on].mean(),
                    older=(high&(age>=48))[on].mean(),active=(w["thickening_m"][on]>=100).mean(),
                    stretched=(ext[on]>.1).mean(),quiet=((gain<1000)&(ext<.05)&(w["crust_type"]==1))[on].mean(),
                    upper=w["original_m"][on].sum(),lower=w["buried_original_m"][on].sum()))
    write_rows(root/"components.csv",rows)
    write_rows(root/"clean"/"manifest.csv",images)


if __name__=="__main__":
    root = Path(sys.argv[1])
    profiles(root)
    histories(root)
    show(root)
