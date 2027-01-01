"""Diagnostic crops and material traces. Read only numerical checkpoints."""
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure
from scipy import ndimage

from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from coasts_metrics import reduce4
from coasts_views import crop
from inland_review import regions, relief, STEPS
from remnant_review import shares
from coasts_review import fields

# Fixed before inspecting candidate crops. (z,x), centred on a front,
# the interior of a crescent and a lake, respectively.
LOCATIONS = {"355": (143,227), "9319": (339,167), "2026": (272,326)}
TERRAIN = elevation_style(0.)
RANGE = dict(cmap="magma",vmin=0,vmax=2200)


def load(p,t):
    datum = json.loads((p/"config.json").read_text())["datum"]
    with np.load(p/f"t{t}.npz") as a:
        d = {k:a[k] for k in ("crust_id elevation_m thickness_m uplift_m extension cut_m sediment_m "
                              "seed_province lake_depth_m runoff marine volcanic_m basin overflow").split()}
        d["support"] = a["basement_support_m"] if "basement_m" in a else np.zeros_like(d["cut_m"])
    d["h"] = d["elevation_m"]-datum
    d["r"] = relief(d["h"],11)
    return d


def panel(ax, field, title, style=TERRAIN):
    ax.set_title(title,fontsize=10,loc="left")
    ax.set_axis_off()
    return ax.imshow(field,interpolation="nearest",**style)


def diagnose(out,p,t,site):
    d = load(p,t)
    fig = Figure(figsize=(13,7),layout="constrained")
    axes = fig.subplots(2,4)
    for ax,(k,title,style) in zip(axes.flat,[
        ("h","Clean terrain",TERRAIN),("r","29 km range (m)",RANGE),
        ("thickness_m","Crust thickness (m)",dict(vmin=25000,vmax=62000,cmap="viridis")),
        ("seed_province","Inherited material",dict(vmin=0,vmax=3,cmap="Set2",)),
        ("extension","Log stretch",dict(vmin=0,vmax=.25,cmap="cividis")),
        ("uplift_m","Retained uplift (m)",dict(vmin=0,vmax=3000,cmap="inferno")),
        ("cut_m","Bedrock removed (m)",dict(vmin=0,vmax=600,cmap="copper")),
        ("sediment_m","Sediment stock (m)",dict(vmin=0,vmax=300,cmap="YlGnBu"))]):
        im = panel(ax,crop(d[k],site,56),title,style)
        bar = fig.colorbar(im,ax=ax,orientation="horizontal",shrink=.86,pad=.02)
        bar.ax.tick_params(labelsize=8)
        if k=="seed_province":
            bar.set_ticks([0,1,2,3],labels=["Ocean","Margin","Core","Belt"])
    fig.suptitle(f"{p.name}   /   M20 control   •   t{t}   •   292 km centred at (z, x) {site}")
    fig.savefig(out/f"material-{t}.png",dpi=132)


def rivers(ax,d,site,r):
    panel(ax,crop(d["h"],site,r),"Drainage • flow ≥50")
    q = crop(d["runoff"],site,r)
    lakes = crop(d["lake_depth_m"],site,r)>0
    z,x = np.where(lakes)
    ax.scatter(x,z,s=5,marker="s",color="#36caef",linewidth=0)
    z,x = np.where((q>=50)&~crop(d["marine"],site,r))
    ax.scatter(x,z,s=np.clip(np.sqrt(q[z,x]),5,30),color="#144289",linewidth=0)


def compare(out,seed,arms,beds):
    fig = Figure(figsize=(13,3*len(arms)),layout="constrained")
    axes = fig.subplots(len(arms),5)
    site = LOCATIONS[seed]
    for i,(arm,d) in enumerate(zip(arms,beds)):
        ax = axes[i]
        panel(ax[0],crop(d["h"],site),arm.title())
        panel(ax[1],crop(d["r"],site),"29 km range • 0–2200 m",RANGE)
        panel(ax[2],crop(d["support"],site),"Root • −950 to +950 m",
              dict(vmin=-950,vmax=950,cmap="RdBu_r"))
        rivers(ax[3],d,site,48)
        panel(ax[4],crop(reduce4(d["h"],0,0),np.array(site)//4,12),"4×4 mean")
    fig.suptitle(f"{seed}   /   t192   •   250 km centred at (z, x) {site}   •   cyan lakes")
    fig.savefig(out/"comparison.png",dpi=140)


def choose(d):
    # Follow the heart of the largest gentle middle-height province,
    # restricting the tracer to a crust ID already present at t0.
    _,labels = regions(d["h"],1)
    eligible = d["crust_id"]<labels.size
    sizes = np.bincount(labels.ravel())
    largest = np.argmax(np.where(eligible,sizes[labels]*(labels>0),0))
    k = labels.flat[largest]
    assert k>0
    region = labels==k
    depth = ndimage.uniform_filter(region.astype(float),9,mode="wrap")
    z,x = np.unravel_index(np.where(eligible&region,depth,-1).argmax(),region.shape)
    return d["crust_id"][z,x],region


def trace(out,paths,seed,arm,final):
    key,mask = choose(final)
    fig = Figure(figsize=(14,8),layout="constrained")
    axes = fig.subplots(3,4)
    rows = []
    records = []
    for j,t in enumerate(STEPS):
        for i,name in enumerate(("control",arm)):
            d = load(paths[name],t)
            z,x = np.argwhere(d["crust_id"]==key)[0].tolist()
            site = z,x
            a = axes[i,j]
            panel(a,crop(d["h"],site,40),f"{name.title()}   t{t}   •   {site}")
            a.axhline(40,color="white",lw=.7,alpha=.6)
            a.plot(40,40,"+",color="black")
            h = crop(d["h"],site,40)[40]
            ax = axes[2,j]
            km = np.arange(-40,40)*2.6090625
            ax.plot(km,h,lw=1.5,label=name.title(),color=("#185887","#be532e")[i])
            ax.axhspan(800,1800,color="#e9b95d",alpha=.16)
            ax.axhline(0,lw=.6,color="grey")
            ax.set_ylim(-1200,4200)
            ax.set_xlabel("East offset (km)")
            if not j:
                ax.set_ylabel("Height (m)")
                ax.legend(fontsize=8)
            keys = ("h","r","support","thickness_m","seed_province","extension","uplift_m",
                    "cut_m","sediment_m","lake_depth_m","runoff","basin","overflow")
            rows.append(dict(arm=name,t=t,id=key,z=z,x=x,**{k:d[k][site] for k in keys}))
            for n,dx in enumerate(km):
                records.append(dict(arm=name,t=t,dx_km=dx,**{k:d[k][z,(x+n-40)%d[k].shape[1]] for k in keys}))
    fig.suptitle(f"{seed}   /   Parcel {key}   •   east–west sections through the same crust   •   shading 800–1800 m")
    fig.savefig(out/"history.png",dpi=136)
    write_rows(out/"history.csv",rows)
    write_rows(out/"sections.csv",records)
    # Same final footprint in control and trial, all offsets.
    rows = []
    for name in ("control",arm):
        d = load(paths[name],192)
        for z in range(4):
            for x in range(4):
                h = reduce4(d["h"],z,x)
                _,idx = regions(h,4)
                cover = np.roll(idx.repeat(4,0).repeat(4,1),(-z,-x),(0,1))
                counts = np.bincount(cover[mask])[1:]
                rows.append(dict(arm=name,z=z,x=x,area=mask.sum(),
                    native_h=np.median(d["h"][mask]),native_r=np.median(d["r"][mask]),
                    native_uplift=np.median(d["uplift_m"][mask]),native_cut=np.median(d["cut_m"][mask]),
                    native_root=np.median(d["support"][mask]),wet=(d["lake_depth_m"][mask]>0).sum(),
                    overlap=counts.sum(),largest=counts.max(initial=0)))
    write_rows(out/"footprint.csv",rows)


def outlets(out,paths):
    d = {}
    for name,path in paths.items():
        datum = json.loads((path/"config.json").read_text())["datum"]
        d[name] = fields(path,192,datum)
    ref = d["control"]
    def major(a):
        return np.argsort(-np.where(a["marine"],a["runoff"],0).ravel())[:10]
    def sources(a,n):
        mask = np.zeros_like(a["marine"])
        mask.flat[n] = True
        return shares(a,mask)
    first = [(k,sources(ref,k)) for k in major(ref)[:3]]
    rows = []
    for arm,a in d.items():
        weights = [(k,sources(a,k)) for k in major(a)]
        for rank,(n,b) in enumerate(first,1):
            shared,k = max((np.minimum(b,w).sum(),k) for k,w in weights)
            z,x = divmod(n,a["h"].shape[1])
            i,j = divmod(k,a["h"].shape[1])
            rows.append(dict(arm=arm,rank=rank,z=z,x=x,q=b.sum(),new_z=i,new_x=j,
                             new_q=a["runoff"][i,j],shared=shared))
    write_rows(out/"rivers.csv",rows)


def banks(out,paths):
    site = 479,314
    fig = Figure(figsize=(10,6),layout="constrained")
    axes = fig.subplots(len(paths),3)
    rows = []
    for i,(arm,p) in enumerate(paths.items()):
        d = load(p,192)
        h,v,sea = [crop(d[k],site,40) for k in ("h","volcanic_m","marine")]
        band = sea & (h>=-500)
        rows.append(dict(arm=arm,marine500=band.sum(),lost=(band&(h-v< -500)).sum()))
        panel(axes[i,0],h,arm.title()+"  •  bed")
        panel(axes[i,1],h-v,"Subtract surviving volcanic rock")
        panel(axes[i,2],band,"Marine • upper 500 m",dict(cmap="Blues",vmin=0,vmax=1))
    fig.suptitle("2026   /   80 cells across the z cut   •   centre (479, 314)")
    fig.savefig(out/"banks.png",dpi=140)
    write_rows(out/"banks.csv",rows)


def run(root,s,arms):
    out = root/"analysis"/s
    paths = {a:root/a/s for a in arms}
    diagnose(out,paths["control"],192,LOCATIONS[s])
    if s!="2026":
        diagnose(out,paths["control"],96,(181,339) if s=="355" else (418,218))
    beds = [load(p,192) for p in paths.values()]
    compare(out,s,arms,beds)
    trace(out,paths,s,arms[-1],beds[-1])
    outlets(out,paths)
    if s=="2026":
        banks(out,paths)


if __name__=="__main__":
    run(Path(sys.argv[1]),sys.argv[2],sys.argv[3:])
