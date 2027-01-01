"""Matched regions, phase survival and parcel histories for M20."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure
from scipy import ndimage

from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from coasts_review import fields, STEPS
from coasts_metrics import reduce4
from remnant_review import shares

ARMS = ("baseline", "setback", "centres", "shelf", "combined")
LABEL = ("M19", "Setback", "With centres", "Settling only", "Combined")


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def data(root, seed, arm, t=192):
    p = root/arm/seed
    return fields(p, t, json.loads((p/"config.json").read_text())["datum"])


def crop(a, site, r=48):
    indices = [np.arange(i-r,i+r)%n for i,n in zip(site,a.shape)]
    return a[np.ix_(*indices)]


def panel(ax, a, title, style=None):
    ax.set_title(title, fontsize=10)
    ax.set_axis_off()
    ax.imshow(a, interpolation="nearest", **(style or elevation_style(0.)))


def trench(out, base, trial):
    fig = Figure(figsize=(12,7), layout="constrained")
    axes = fig.subplots(2,4)
    for i,d in enumerate((base,trial)):
        def local(k):
            return crop(d[k], (115,328))
        h, tr = local("h"), local("trench_m")
        key = "Control" if not i else "Centres"
        panel(axes[i,0], h, key+" • bed")
        panel(axes[i,1], h-tr, "Subtract trench only")
        panel(axes[i,2], -tr, "Trench depth • 0–1600 m", dict(cmap="magma",vmin=0,vmax=1600))
        panel(axes[i,3], local("age_steps"), "Age and plate contact", dict(cmap="cividis"))
        p = local("plate_id")
        edge = (p != np.roll(p,1,axis=1))
        z,x = np.where(edge & (np.arange(96)>0))
        axes[i,3].scatter(x,z,s=1,color="white",linewidths=0)
    fig.suptitle("1103   /   t192   •   96 cells centred at z115 x328")
    fig.savefig(out/"trench.png",dpi=145)
    rows = []
    for arm,d in zip(("baseline","centres"),(base,trial)):
        for x in range(280,376):
            i = 115,x
            rows.append(dict(arm=arm,x=x,**{k:d[k][i] for k in
                ("plate_id","age_steps","trench_m","volcanic_m","h")}))
    write_rows(out/"section.csv",rows)


def margins(root, seed, out, final):
    # Track matched, initially present parcels, at the strongest concentration
    # of newly broad centres (1103) or losses (2026).
    a,b = [np.load(out/k/"masks.npz")["platform192"] for k in ("baseline","shelf")]
    change = (b & ~a) if seed=="1103" else (a & ~b)
    ids = final["crust_id"]
    valid = change & (ids<ids.size)
    assert valid.any()
    density = ndimage.uniform_filter(valid.astype(float),15,mode="wrap")
    z,x = np.unravel_index(np.where(valid,density,-1).argmax(),valid.shape)
    key = ids[z,x]
    records = []
    fig = Figure(figsize=(13,7),layout="constrained")
    axes = fig.subplots(3,4)
    for j,t in enumerate(STEPS):
        for i,arm in enumerate(("baseline","shelf")):
            d = data(root,seed,arm,t)
            site = tuple(int(k[0]) for k in np.where(d["crust_id"]==key))
            h = crop(d["h"],site,24)
            ax = axes[i,j]
            panel(ax,h,f"{LABEL[i*3]}   t{t}   •   {site}")
            ax.axhline(24,color="white",alpha=.6,lw=.8)
            ax.plot(24,24,marker="+",color="black")
            local = h[22:27,22:27]
            records.append(dict(arm=arm,t=t,z=site[0],x=site[1],id=key,
                  relief=np.ptp(local),**{k:d[k][site] for k in
                  ("h","marine","sediment_m","cut_m","tectonic_m")}))
            ax = axes[2,j]
            ax.plot(np.arange(-24,24), h[24], label=LABEL[i*3],lw=1.6-i*.5)
            ax.axhspan(-200,0,color="teal",alpha=.06)
            ax.set_ylim(-1200,800)
            ax.set_xlabel("East offset (cells)")
            if j==0:
                ax.set_ylabel("Bed relative to sea (m)")
                ax.legend(fontsize=8)
    fig.suptitle(f"{seed}   /   Parcel {key}   •   shallow band shaded, sections clipped at −1200 and +800 m")
    fig.savefig(out/"shelf.png",dpi=140)
    write_rows(out/"shelf.csv",records)


def regional(seed, out, maps):
    boxes = ([(115,328),(233,435),(169,384),(230,326)] if seed=="1103" else
             [(95,349),(325,270),(246,488),(320,120)])
    fig = Figure(figsize=(13,2.9*len(boxes)),layout="constrained")
    axes = fig.subplots(len(boxes),5)
    for i,site in enumerate(boxes):
        for j,arm in enumerate(ARMS):
            panel(axes[i,j],crop(maps[arm]["h"],site),f"{LABEL[j]}  •  {site}")
    fig.suptitle(f"{seed}   /   t192   •   96-cell regions centred at (z, x)")
    fig.savefig(out/"regions.png", dpi=145)


def survival(seed,out,maps):
    site = {"1103": (233,435), "2026": (95,349), "7351": (110,57)}[seed]
    gate = 1
    arms = ("baseline","centres") if seed=="7351" else ("baseline","centres","combined")
    fig = Figure(figsize=(12,2.7*len(arms)), layout="constrained")
    axes = fig.subplots(len(arms),5)
    for i,arm in enumerate(arms):
        h = maps[arm]["h"]
        panel(axes[i,0], crop(h,site,40), LABEL[ARMS.index(arm)]+"   •   native")
        for j,(z,x) in enumerate(((0,0),(1,2),(3,3)),1):
            centre = ((site[0]+z)//4,(site[1]+x)//4)
            panel(axes[i,j],crop(reduce4(h,z,x),centre,10),f"4×4   •   shift {z}, {x}")
        rows = [r for r in read(out/arm/"passages.csv") if int(r["id"])==gate]
        w = np.array([float(r["width"]) for r in rows]).reshape(4,4)
        ax = axes[i,4]
        ax.imshow(w,vmin=0,vmax=70,cmap="Blues")
        ax.set_title(f"Gate {gate} width (cells)",fontsize=10)
        for (z,x),v in np.ndenumerate(w):
            ax.text(x,z,f"{v:.0f}",ha="center",va="center",color="white" if v>37 else "black")
        ax.set_xticks(range(4))
        ax.set_yticks(range(4))
    fig.suptitle(f"{seed}   /   t192   •   islands near {site} and independent gateway by shift (z, x)")
    fig.savefig(out/"survival.png",dpi=140)


def summary(root,seed,out,arms):
    rows = []
    for arm in arms:
        p = out/arm
        base = read(p/"maps.csv")[-1]
        v = read(p/"volcano.csv")[0]
        budget = read(p/"budget.csv")[0]
        gates = read(p/"gates.csv")
        phases = read(p/"passages.csv")
        sites = [r for r in read(p/"sites.csv") if r["kind"]=="volcanic"]
        labels = np.load(p/"masks.npz")["islands"]
        span = 0.
        for r in sites:
            m = labels==int(r["id"])
            # Minimal wrapped bounding rectangle of each wholly oceanic island.
            for axis in (0,1):
                idx = np.flatnonzero(m.any(axis))
                n = m.shape[1-axis]
                span = max(span,n-np.diff(np.r_[idx,idx[0]+n]).max()+1)
        rows.append(dict(arm=arm,**base,built=v["built"],span=span,
              robust=sum(int(r["separate"])==16 for r in sites),
              old_hits=sum(int(r["separate"]) for r in sites if int(r["old"])),
              closed=sum(r["open"]=="False" for r in gates),
              phase_closed=sum(r["open"]=="False" for r in phases),
              **{k:budget[k] for k in ("shelf","offshore","stock","error","seconds")}))
    write_rows(out/"summary.csv",rows)


def run(root,seed):
    out = root/"analysis"/seed
    arms = ARMS if seed!="7351" else ("baseline","centres")
    maps = {a:data(root,seed,a) for a in arms}
    control,trial = maps["baseline"],maps["centres"]
    summary(root,seed,out,[*arms,"front","islands"] if seed!="7351" else arms)
    if seed=="1103":
        trench(out,control,trial)
    if seed!="7351":
        regional(seed,out,maps)
        margins(root,seed,out,control)
    survival(seed,out,maps)
    # Recover the destination of the largest baseline river even if it moved.
    q = np.where(control["marine"],control["runoff"],0)
    a = shares(control,q==q.max())
    rows = []
    for arm,d in maps.items():
        for n in np.argsort(-np.where(d["marine"],d["runoff"],0).ravel())[:12]:
            z,x = divmod(n,q.shape[1])
            mask = np.zeros(q.shape,bool)
            mask[z,x] = True
            shared = np.minimum(shares(d,mask),a).sum()
            rows.append(dict(arm=arm,z=z,x=x,q=d["runoff"][z,x],shared=shared))
    write_rows(out/"river.csv",rows)


if __name__=="__main__":
    for seed in sys.argv[2:]:
        run(Path(sys.argv[1]),seed)
