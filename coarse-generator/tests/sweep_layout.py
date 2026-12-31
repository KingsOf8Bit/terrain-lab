"""Reproduce eight initial pairs and follow the predeclared long subset."""
import csv
import json
from time import perf_counter

import numpy as np
from matplotlib.figure import Figure
from scipy.ndimage import uniform_filter

from coarse_world.connectivity import wrapped_labels
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from coarse_world.tectonics import initialize
from coarse_world.water import distance_to_land, marine_mask, water_metrics
from horizon_basins import connections
from sweep_coverage import ROOT, history

PLAN=json.loads((ROOT/"plan.json").read_text())


def geometry(e,datum):
    land=e>datum
    sea=marine_mask(e,datum)
    w=land.shape[1]
    labels=wrapped_labels(land)
    sizes=np.bincount(labels.ravel())
    sizes[0]=0
    ranks=sorted(sizes[1:].tolist(),reverse=True)
    small=land & (sizes[labels]<=256)
    dist=distance_to_land(land)
    interior=distance_to_land(~land)
    stats=dict(datum=datum,dry=land.mean(),marine=sea.mean(),count=len(ranks),
               ranks=" ".join(map(str,ranks)),largest=ranks[0]/sum(ranks),
               small_cells=small.sum(),small_components=sum(k<=256 for k in ranks))
    for k,a in (("marine",dist[sea]),("land",interior[land])):
        for q in (10,50,90,99,100):
            stats[f"{k}_q{q}"]=np.percentile(a,q)/w
        for n in PLAN["thresholds"]:
            stats[f"{k}_ge{n}"]=np.mean(a>=n)
    local={}
    for name,mask in (("small",small),("near",sea&(dist<=8))):
        density=uniform_filter(mask.astype(float),64,mode="wrap")
        z,x=np.unravel_index(np.argmax(density),land.shape)
        stats.update({name+"_peak":density[z,x],name+"_x":x,name+"_z":z})
        local[name]=density
    return stats,(dist,interior,local)


def basin(folder,field,ax):
    """Show a single widest qualifying candidate, including every rim exit."""
    sea=marine_mask(field,0)
    metrics,dist,_=water_metrics(field>0)
    choices=metrics["basins"]
    if not choices:
        draw_map(ax,field,"No candidate",**elevation_style(0))
        return dict(candidates=0,width=None,gate=None,exits=None)
    c=choices[0]
    z,x=c["z"],c["x"]
    radius=(c["gateway_width"]+1)/2
    labels=wrapped_labels(dist>radius,diagonal=False)
    area=sea & (distance_to_land(labels==labels[z,x])<radius)
    parts=wrapped_labels(area,diagonal=False)
    pocket=parts==parts[z,x]
    source=sea & (dist>=.8*dist[sea].max()) & ~pocket
    centre=np.zeros_like(sea)
    centre[z,x]=True
    mouths,paths=connections(sea,pocket,source,centre,dist)
    np.savez_compressed(folder/"exits.npz",marine=sea,pocket=pocket,mouths=mouths,source=source)
    (folder/"routes.json").write_text(json.dumps(dict(candidates=choices,paths=paths)))
    offset=np.array(field.shape)//2-[z,x]
    def roll(a):
        return np.roll(a,offset,axis=(0,1))
    title=f"Width {c['basin_width']:.0f}   /   {len(paths)} rim exits"
    draw_map(ax,roll(field),title,**elevation_style(0))
    ax.contour(roll(pocket),[.5],colors="#ffe451",linewidths=1.1)
    ax.contour(roll(source),[.5],colors="#7ad7ff",linewidths=.6)
    for path in paths:
        pixels=np.unravel_index(path["flat_indices"],field.shape)
        iz,ix=(np.array(pixels).T+offset).T%np.array(field.shape)[:,None]
        assert source[pixels[0][-1],pixels[1][-1]] and sea[pixels].all()
        ax.scatter(ix,iz,s=1,color="#ff7356",linewidths=0)
    cuts(ax,offset,field.shape)
    return dict(candidates=len(choices),width=c["basin_width"],gate=c["gateway_width"],exits=len(paths))


def cuts(ax,offset,shape):
    z,x=offset%np.array(shape)
    ax.axvline(x-.5,color="white",lw=.7,ls=":")
    ax.axhline(z-.5,color="white",lw=.7,ls=":")


def long_pair(seed,initial):
    folders=[ROOT/k/str(seed) for k in ("after","cluster")]
    a,b=map(history,folders)
    changes=[u["step"] for u,v in zip(a["states"],b["states"]) if u["velocity_xz"]!=v["velocity_xz"]]
    print(seed,"first different motion input",min(changes,default=None))
    fig=Figure(figsize=(16,8.5),layout="constrained")
    axes=fig.subplots(2,4)
    reg=Figure(figsize=(16,8.5),layout="constrained")
    zoom=reg.subplots(2,4)
    rows,basins=[],[]
    for i,(folder,(start,datum)) in enumerate(zip(folders,initial)):
        name=("Hierarchy","Clustered")[i]
        for j,t in enumerate(PLAN["checkpoints"]):
            with np.load(folder/f"t{t}.npz") as w:
                e=w["elevation_m"]
                if not t:
                    np.testing.assert_array_equal(start,e)
            stats,(dist,interior,local)=geometry(e,datum)
            rows.append(dict(seed=seed,layout=name,t=t,changed_motion=min(changes,default=None),**stats))
            field=e-datum
            image=draw_map(axes[i,j],field,f"{name}  /  t {t}  /  {stats['dry']:.1%} dry",**elevation_style(0))
        basins.append(dict(seed=seed,layout=name,**basin(folder,field,zoom[i,3])))
        if not i:
            offset=np.array(field.shape)//2-np.unravel_index(dist.argmax(),field.shape)
        roll=lambda a:np.roll(a,offset,axis=(0,1))
        for col,(data,title,style) in enumerate(((field,name,elevation_style(0)),
             (dist-interior,"Offshore (+) and inland (−)",dict(cmap="RdBu",vmin=-80,vmax=80)),
             (local["small"],"Small islands in 64² windows",dict(cmap="inferno",vmin=0,vmax=.1)))):
            ax=zoom[i,col]
            bar=draw_map(ax,roll(data),title,**style)
            cuts(ax,offset,field.shape)
            if i and col:
                reg.colorbar(bar,ax=zoom[:,col],orientation="horizontal",pad=.02,
                             label="Cell centres" if col==1 else "Area fraction",extend="both")
    fig.colorbar(image,ax=axes,orientation="horizontal",pad=.02,aspect=70,label="Elevation relative to each initial datum (m)")
    fig.suptitle(f"Seed {seed}   /   30% dry at initialization   /   sustained turns every 24 units")
    fig.savefig(ROOT/f"paired-{seed}.png",dpi=125)
    reg.suptitle(f"Seed {seed}   /   t 192   /   dotted export cuts   /   separately centered pockets in yellow, paths in red to blue reference")
    reg.savefig(ROOT/f"regional-{seed}.png",dpi=130)
    return rows,basins


def main():
    start=perf_counter()
    with open("../runs/m9/layout.csv") as f:
        archived={(int(r["seed"]),r["experiment"]):r for r in csv.DictReader(f)}
    initial,series,basins=[],[],[]
    for seed in PLAN["initial"]:
        pair=[]
        for i,name in enumerate(("Hierarchy","Clustered fragments")):
            w,f=initialize(Grid(*PLAN["grid"]),seed,clustered=bool(i))
            if i:
                np.testing.assert_array_equal(w.plate_id,p)
                np.testing.assert_array_equal(f.velocity_xz,v)
            p,v=w.plate_id,f.velocity_xz
            e=w.elevation()
            datum=float(np.quantile(e,.70))
            pair.append((e,datum))
            stats,_=geometry(e,datum)
            old=archived[seed,name]
            assert datum==float(old["datum"]) and stats["marine_ge48"]==float(old["far_48"])
            initial.append(dict(seed=seed,layout=name,**stats))
        if seed in PLAN["long"]:
            rows,doors=long_pair(seed,pair)
            series.extend(rows)
            basins.extend(doors)
    for name,rows in (("initial",initial),("geography",series),("gateways",basins)):
        write_rows(ROOT/(name+".csv"),rows)
    print("Layout seconds",perf_counter()-start)


if __name__=="__main__":
    main()
