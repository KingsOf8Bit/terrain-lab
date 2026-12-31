"""Local pocket footprints and explicit paths to broad water via each exterior opening."""
from collections import deque
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from matplotlib.figure import Figure
from matplotlib.colors import ListedColormap

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.water import distance_to_land, marine_mask, water_metrics

ROOT = Path("../runs/m9")


def routes(water, seeds):
    """Four-neighbour breadth-first tree to the nearest reference."""
    nz,nx = water.shape
    allowed = water.ravel()
    prev = np.full(water.size,-1)
    starts = np.flatnonzero(water & seeds)
    prev[starts] = starts
    q = deque(starts.tolist())
    while q:
        i=q.popleft()
        z,x=divmod(i,nx)
        for j in (z*nx+(x+1)%nx,z*nx+(x-1)%nx,(i+nx)%water.size,(i-nx)%water.size):
            if allowed[j] and prev[j]<0:
                prev[j]=i
                q.append(j)
    return prev


def chain(prev,i):
    result=[int(i)]
    while prev[i]!=i:
        i=prev[i]
        result.append(int(i))
    return result


def connections(marine,footprint,source,centre,dist):
    outside=routes(marine & ~footprint, source)
    inside=routes(marine & footprint, centre)
    interior=(inside>=0).reshape(marine.shape)
    rim=(outside>=0).reshape(marine.shape) & np.logical_or.reduce([
        np.roll(interior,s,axis) for s in (-1,1) for axis in (0,1)])
    mouths=wrapped_labels(rim)
    paths=[]
    nz,nx=marine.shape
    for k in range(1,mouths.max()+1):
        sites=np.flatnonzero(mouths==k)
        door=sites[np.argmax(dist.ravel()[sites])]
        z,x=divmod(int(door),nx)
        near=next(i for i in (z*nx+(x+1)%nx,z*nx+(x-1)%nx,(door+nx)%marine.size,(door-nx)%marine.size)
                  if inside[i]>=0)
        path=chain(inside,near)[::-1]+chain(outside,door)
        paths.append(dict(mouth_x=x,mouth_z=z,rim_cells=len(sites),route_min_cells=float(
            2*dist.ravel()[path].min()-1),flat_indices=path))
    return mouths,paths


def study(seed):
    folder=ROOT/f"epochs/seed-{seed}"
    anchor=np.load(folder/"t24.npz")["elevation_m"]
    metrics,d,_=water_metrics(anchor>0)
    if not metrics["basins"]:
        return []
    candidate=metrics["basins"][0]
    z,x=candidate["z"],candidate["x"]
    cut=(candidate["gateway_width"]+1)/2
    labels=wrapped_labels(d>cut, diagonal=False)
    core=labels==labels[z,x]
    # A fixed geographic footprint. No shorelines are edited.
    pocket=(distance_to_land(core)<cut) & marine_mask(anchor,0)
    labels=wrapped_labels(pocket,diagonal=False)
    pocket=labels==labels[z,x]
    fig=Figure(figsize=(15,8), layout="constrained")
    axes=fig.subplots(2,4)
    rows=[]
    for j,t in enumerate((0,24,96,192)):
        e=np.load(folder/f"t{t}.npz")["elevation_m"]
        sea=marine_mask(e,0)
        dist=distance_to_land(e>0)
        reference=sea & (dist>=.8*dist[sea].max()) & ~pocket
        centre=np.zeros_like(sea)
        centre[z,x]=True
        mouths,paths=connections(sea,pocket,reference,centre,dist)
        np.savez_compressed(folder/f"basin-{t}.npz",footprint=pocket,marine=sea,references=reference,mouths=mouths)
        (folder/f"routes-{t}.json").write_text(json.dumps(dict(anchor=candidate,paths=paths)))
        rows.append(dict(seed=seed,t=t,x=x,z=z,window=pocket.sum(),marine_in_window=(sea&pocket).sum(),
                         centre_clearance=dist[z,x],centre_marine=int(sea[z,x]),openings=len(paths)))
        field=np.where(sea,1,0)
        field[reference]=2
        field[pocket & sea]=3
        for i,r in enumerate((256,105)):
            ax=axes[i,j]
            u=np.arange(-r,r)
            ax.imshow(field[np.ix_((z+u)%512,(x+u)%512)],interpolation="nearest",
                      extent=(-r-.5,r-.5,r-.5,-r-.5),cmap=ListedColormap(
                          ["#c4b98a","#78aebe","#123b60","#4bc9ae"]),vmin=0,vmax=3)
            for path in paths:
                zz,xx=np.divmod(path["flat_indices"],512)
                xx,zz=(xx-x+256)%512-256,(zz-z+256)%512-256
                jumps=np.flatnonzero((abs(np.diff(xx))>1)|(abs(np.diff(zz))>1))+1
                for seg in np.split(np.arange(len(xx)),jumps):
                    ax.plot(xx[seg],zz[seg],color="#502054",lw=1)
                ax.scatter((path["mouth_x"]-x+256)%512-256,(path["mouth_z"]-z+256)%512-256,
                           s=17,c="#e03927",zorder=3)
            ax.scatter(0,0,marker="+",s=30,c="white",zorder=5)
            ax.set(xlim=(-r-.5,r-.5),ylim=(r-.5,-r-.5),xticks=[],yticks=[])
            ax.axvline((256-x)%512-256-.5,color="white",ls="--",lw=.85)
            ax.axhline((256-z)%512-256-.5,color="white",ls="--",lw=.85)
        axes[0,j].set_title(f"t = {t}    /    {len(paths)} rim exits")
        axes[1,j].set_title(f"{100*rows[-1]['marine_in_window']/pocket.sum():.1f}% of window marine")
    fig.suptitle(f"Seed {seed}    /    Reference at ({x}, {z})    /    Green water in t = 24 footprint    /    Routes to dark blue open water    /    Dashed cuts")
    fig.savefig(folder/"basin.png",dpi=115)
    return rows


if __name__=="__main__":
    start=perf_counter()
    seeds=json.loads((ROOT/"plan.json").read_text())["long_epochs"]
    write_rows(ROOT/"basins.csv",[r for s in seeds for r in study(s)])
    print("Basin seconds",perf_counter()-start)
