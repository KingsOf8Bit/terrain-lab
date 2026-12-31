"""Map and history panels drawn only from exported arrays."""
import csv
import json
from time import perf_counter

from matplotlib import colormaps
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
import numpy as np

from coarse_world.render import draw_map,elevation_style
from horizon_coast import ROOT

coverage=list(csv.DictReader((ROOT/"coverage.csv").open()))
palette=ListedColormap(list(colormaps["tab10"].colors)+list(colormaps["tab20b"].colors))


def map_panel(folder,h):
    seed, mode=h["seed"],h["mode"]
    times=[0,24,96,192] if h["duration"]==192 else [0,12,24]
    c=next(r for r in coverage if int(r["seed"])==seed and r["mode"]==mode and r["arm"]=="draw")
    datum=float(c["datum"])
    fig=Figure(figsize=(4.2*len(times),16),layout="constrained")
    axs=fig.subplots(4,len(times))
    for j,t in enumerate(times):
        with np.load(folder/f"t{t}.npz") as a:
            for i,(key,label,style) in enumerate([
              ("elevation_m","Original datum",elevation_style(0)),
              ("elevation_m","Calibrated",elevation_style(0)),
              ("plate_id","Plate ID",dict(cmap=palette,vmin=-.5,vmax=29.5)),
              ("age_steps","Crust age",dict(cmap="magma",vmin=0,vmax=550))]):
                field=a[key]-datum if i==1 else a[key]
                im=draw_map(axs[i,j],field,f"{label}   /   t = {t}",**style)
                if j==0 and i in (1,3):
                    fig.colorbar(im,ax=axs[i,:],orientation="horizontal",pad=.02,aspect=60,
                                 label="Metres relative to each fixed datum" if i==1 else "Age in model time units")
    fig.suptitle(f"Seed {seed}    /    {mode}    /    Initial marine target {float(c['target']):.1%}    /    Calibrated datum {datum:+.0f} m")
    fig.savefig(folder/"maps.png",dpi=108)


def timeseries(folder,h):
    states=h["states"]
    t=np.arange(len(states))
    n=len(states[-1]["areas"])
    areas=np.array([s["areas"]+[0]*(n-len(s["areas"])) for s in states])
    edges=[set(map(tuple,s["contacts"])) for s in states]
    pairs=sorted(set.union(*edges))
    fig=Figure(figsize=(16,10),layout="constrained")
    axes=fig.subplot_mosaic([["paths","area"],["paths","boundary"],["paths","contacts"]],height_ratios=[1,1,1.45])
    ax=axes["area"]
    ax.stackplot(t,areas.T,colors=palette.colors[:n],labels=range(n))
    ax.legend(ncol=9,fontsize=7,loc="upper center",bbox_to_anchor=(.5,1.28))
    ax.set(ylabel="Plate area (cells)", xlim=(0,t[-1]),ylim=(0,areas[0].sum()))
    ax=axes["boundary"]
    types=np.array([s["boundaries"] for s in states[1:]])
    ax.stackplot(t[1:],types[:,2:].T,labels=["Opening","Collision","Mixed","Other","Repair","Ocean pair"])
    ax.legend(ncol=3,fontsize=8)
    ax.set(ylabel="Event sites",xlim=(0,t[-1]))
    ax=axes["contacts"]
    matrix=np.array([[p in e for e in edges] for p in pairs])
    ax.imshow(matrix,interpolation="nearest",aspect="auto",cmap="Blues",vmin=0,vmax=1)
    ax.set(yticks=range(len(pairs)),yticklabels=[f"{a}–{b}" for a,b in pairs],xlabel="Elapsed time",ylabel="Adjacent pair")
    ax.tick_params(axis="y",labelsize=6)
    ax=axes["paths"]
    tr=np.load(folder/"tracers.npz")["rows"]
    start=tr[tr[:,0]==0]
    for k in np.unique(start[:,8]):
        for sample in start[start[:,8]==k][:9]:
            path=tr[tr[:,1]==sample[1]]
            x,z=path[:,2:4].T
            ax.plot(x,z,color=palette.colors[int(k)],lw=1.3)
            ax.scatter(x[0],z[0],color=palette.colors[int(k)],s=10)
            ax.scatter(x[-1],z[-1],marker="x" if path[-1,7] else "o",
                       color="#a63529" if path[-1,7] else "#223246",s=22)
    for line in (0,512):
        ax.axvline(line-.5,color="#596471",ls=":",lw=1)
        ax.axhline(line-.5,color="#596471",ls=":",lw=1)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set(title="Unwrapped tracks   /   Red × marks loss, dark dots mark survivors",
           xlabel="x (cells)     •     dotted lines mark original cuts",ylabel="z (cells)")
    fig.suptitle(f"Seed {h['seed']}   /   {h['mode']}   /   Tracks colored by starting owner")
    fig.savefig(folder/"history.png",dpi=110)


def handoff(folder,h):
    ev=next(e for e in h["events"] if e.get("daughter")==8)
    t=ev["step"]
    birth=dict(np.load(folder/f"t{t}.npz"))
    sites=birth["plate_id"]==8
    ids=birth["crust_id"][sites]
    times=[0 if t==6 else 12,t,48,96,192]
    fig=Figure(figsize=(19,8.5),layout="constrained")
    axs=fig.subplots(2,5)
    report=[]
    for j,u in enumerate(times):
        a=dict(np.load(folder/f"t{u}.npz"))
        match=np.isin(a["crust_id"],ids,kind="sort")
        track=a["plate_id"]==8
        title=f"t = {u}   /   ID 8 area {track.sum():,}"
        draw_map(axs[0,j],a["plate_id"],title,cmap=palette,vmin=-.5,vmax=29.5)
        draw_map(axs[1,j],a["elevation_m"], f"Cohort present   {match.sum():,}",**elevation_style(0))
        z,x=np.where(match)
        axs[1,j].scatter(x,z,color="#ff2b76",s=.16,alpha=.7,lw=0)
        if track.any():
            axs[0,j].contour(track,levels=[.5],colors=["black"],linewidths=.8)
        report.append(dict(t=u,cohort=int(match.sum()),continental=int(a["crust_type"][match].sum()),
                           seeded_belt=int((a["seed_province"][match]==3).sum()),
                           reworked=int(((a["deformation_age"]>=0)&(a["deformation_age"]<u-t)&match).sum()),
                           area=int(track.sum()),age_mean=float(a["age_steps"][match].mean())))
    (folder/"handoff.json").write_text(json.dumps(report,indent=2))
    fig.suptitle(f"Seed {h['seed']}    /    Daughter 8 born at t = {t}    /    Pink marks the same birth cohort, including its pre-split locations")
    fig.savefig(folder/"handoff.png",dpi=110)


if __name__=="__main__":
    start=perf_counter()
    for f in sorted(ROOT.glob("*/seed-*/history.json")):
        h=json.loads(f.read_text())
        map_panel(f.parent,h)
        timeseries(f.parent,h)
        if h["mode"]=="epochs" and h["seed"] in (61,137):
            handoff(f.parent,h)
    print("Panel seconds",perf_counter()-start)
