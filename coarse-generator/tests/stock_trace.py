"""Follow individual columns and test the first offshore discontinuity in raw fields."""
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from coarse_world import epochs, tectonics
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from coarse_world.subduction import Subduction
from coarse_world.water import distance_to_land
from stock_atlas import parts
from stock_replay import ROOT

FOLDER = ROOT/"2026"
BASE = Path("../runs/m10/after/2026")


def window(field, centre, radius):
    indices = [(c+np.arange(-radius,radius+1)) % n for c,n in zip(centre,field.shape)]
    return field[np.ix_(*indices)]


def trace_fields(w, t, point, event, contributions):
    z,x = point
    sample = dict(event=event,t=t,z=z,x=x)
    for k in ("crust_id","plate_id","crust_type","birth_source","age_steps","thickness_m",
              "extension","uplift_m","e","water","boundary_type","repair","thickening_m"):
        sample[k] = w[k][point] if k in w else 0
    sample.update({k+"_component":v[point] for k,v in contributions.items()})
    return sample


def facet_controls(h):
    """Resume an exact checkpoint, including the polarities inherited by daughters."""
    g = Grid()
    cfg = tectonics.Config(subduction=Subduction(), ocean_arcs=True, reorganize=True)
    initial, f = tectonics.initialize(g, 2026, cfg)
    with np.load(BASE/"t96.npz") as saved:
        w = tectonics.World(step=96, **{k:saved[k] for k in vars(initial) if k!="step"})
    ages = f.arcs.mean_age
    for row in h["events"]:
        if row["kind"]=="split" and row["step"]<=96:
            ages = np.append(ages, ages[row["parent"]])
    f = replace(f, velocity_xz=np.array(h["states"][96]["velocity_xz"]),
                arcs=replace(f.arcs, mean_age=ages))
    for t in range(97,121):
        before = f
        prev = w
        w, _ = tectonics.advance(g, prev, f)
        f = epochs.reorganize(g,prev,w,f,2026,[],24)
    with np.load(FOLDER/"daily/step120.npz") as saved:
        np.testing.assert_array_equal(saved["crust_id"], w.crust_id)
    # Keep old thickness in the new opening to isolate the birth contrast.
    same = np.full_like(f.ridge_thickness_m, w.thickness_m[0,179])
    results = []
    for name, motion, offset in (("observed",f,(0,0)), ("move cuts",f,(71,83)),
                                  ("hold velocities",before,(0,0)),
                                  ("uniform supply",replace(f,ridge_thickness_m=same),(0,0))):
        shift = lambda a: np.roll(a,offset,(0,1))
        state = replace(w,**{k:shift(a) for k,a in vars(w).items() if k!="step"})
        command = replace(motion, site_id=shift(f.site_id),
                          ridge_thickness_m=shift(motion.ridge_thickness_m))
        trace = {}
        new, _ = tectonics.advance(g,state,command,trace)
        if name == "observed":
            actual = new
            with np.load(FOLDER/"daily/step121.npz") as saved:
                np.testing.assert_array_equal(saved["crust_id"], new.crust_id)
                np.testing.assert_array_equal(saved["e"], new.elevation().astype("f4"))
        if name == "move cuts":
            for k,a in vars(actual).items():
                if k != "step":
                    np.testing.assert_array_equal(shift(a),getattr(new,k))
        a = tuple(np.argwhere(new.crust_id==w.crust_id[0,179])[0])
        b = a[0],a[1]+1
        e = new.elevation()
        results.append(dict(arm=name,z=a[0],x=a[1],opening=trace["opening"][b],
                            arrivals=trace["arrivals"][b],left=new.plate_id[a],right=new.plate_id[b],
                            age_jump=new.age_steps[b]-new.age_steps[a],
                            thickness_jump=new.thickness_m[b]-new.thickness_m[a],height_jump=e[b]-e[a]))
    write_rows(ROOT/"facet-controls.csv", results)


def ocean(h):
    # Points are the western members of adjacent pairs, indexed by (z,x).
    points = {"facet":(440,131), "band":(430,216)}
    path = epochs.paths(h)
    with np.load(BASE/"t192.npz") as data:
        end = dict(data)
    fig = Figure(figsize=(15,10),layout="constrained")
    axes = fig.subplots(4,5)
    band = Figure(figsize=(15,10),layout="constrained")
    extra = band.subplots(4,5)
    frames = {"facet": [96,120,121,125,192], "band": [120,156,168,169,192]}
    rows = []
    clear = distance_to_land(end["elevation_m"]>h["datum"])
    for t in range(95,193):
        with np.load(FOLDER/f"daily/step{t}.npz") as data:
            w = dict(data)
        if t==192:
            # M10 repair counts sites over t=97–192. Keep the daily fill mask.
            w.update({k:end[k] for k in (w.keys() & end.keys()) - {"repair"}})
            w["e"] = end["elevation_m"]
        d = parts(w)
        np.testing.assert_allclose(sum(d.values()),w["e"],rtol=0,atol=.002)
        for name,i in points.items():
            owner = end["plate_id"][i]
            centre = (i+(path[t,owner]-path[-1,owner])[::-1])%w["e"].shape
            for side in (0,1):
                final = i[0],i[1]+side
                pos = tuple(centre+[0,side])
                born = end["birth_step"][final]
                if t>=born:
                    assert w["crust_id"][pos]==end["crust_id"][final]
                row = trace_fields(w,t,pos,name,d)
                source = np.unravel_index(end["crust_id"][final]%clear.size,clear.shape)
                ridge = (np.array(source)+[born,-born])%clear.shape
                rows.append(dict(**row, side=side, final_birth=born, tracks_final=t>=born,
                                 final_clearance=clear[final], ridge_z=ridge[0], ridge_x=ridge[1]))
            panels = frames[name]
            if t in panels:
                for j,(field,label,palette,lo,hi) in enumerate((
                    ("plate_id","Owner","tab20",0,19),("age_steps","Age  0–120","magma",0,120),
                    ("thickness_m","Thickness  5.9–8.1 km","viridis",5900,8100),
                    ("e","Elevation  −5.5 to −1 km","ocean",-5500,-1000))):
                    ax = (axes if name=="facet" else extra)[j,panels.index(t)]
                    title = f"t {t}   ({centre[0]}, {centre[1]})" if not j else ""
                    draw_map(ax,window(w[field],centre,27),title,cmap=palette,vmin=lo,vmax=hi)
                    if t == panels[0]:
                        ax.set_ylabel(label)
                    ax.scatter([27,28],[27,27],facecolors="none",edgecolors="white",s=20)
                    if centre[0]<27 or centre[0]>=485:
                        ax.axhline((27-centre[0])%512-.5,ls=":",lw=.8,c="white")
    fig.suptitle("Seed 2026    /    Former plate 5–2 contact    /    Rings follow the same pair from 121    /    Original cut dotted")
    fig.savefig(ROOT/"facet.png",dpi=125)
    band.suptitle("Seed 2026    /    Handoff from 8 to 11 at 156    /    Rings follow the same pair from 169")
    band.savefig(ROOT/"band.png",dpi=125)
    write_rows(ROOT/"offshore.csv", rows)


def events():
    rows = []
    fig = Figure(figsize=(14,9), layout="constrained")
    axes = fig.subplots(3,4)
    for t in [*range(11),*range(118,125)]:
        with np.load(FOLDER/f"daily/step{t}.npz") as data:
            w = dict(data)
        d = parts(w)
        if t<11:
            site = (36,421)
            targets = {"donor":15284,"breakup occupant":805285}
            if t<3:
                del targets["breakup occupant"]
        else:
            site = (182,236)
            targets = {"loser":44364, "winner":118410}
        positions = {"fixed":site}
        if t<11:
            positions["donor start site"] = (29,436)
        for key, identifier in targets.items():
            loc = np.argwhere(w["crust_id"]==identifier)
            if len(loc):
                positions[key] = tuple(loc[0])
        for label, point in positions.items():
            rows.append(trace_fields(w,t,point,label,d))
        if t in (0,1,4,5):
            col = (0,1,4,5).index(t)
            for i, (key,style) in enumerate((("thickness_m",dict(cmap="viridis",vmin=5000,vmax=42000)),
                    ("water",dict(cmap="BrBG",vmin=0,vmax=2)))):
                ax = axes[i,col]
                draw_map(ax,window(w[key],site,38),f"t {t}" if not i else "",**style)
                z,x = np.array(positions["donor"])-site+38
                ax.scatter(x,z,s=62,edgecolors="black",facecolors="none",lw=2)
                ax.scatter(x,z,s=50,edgecolors="white",facecolors="none")
                ax.plot(38,38,"+",color="red")
        if t in (119,120,121,122):
            ax = axes[2,t-119]
            draw_map(ax,window(w["e"],(183,235),24),f"t {t}",**elevation_style(-152.063))
            for label,colour in (("loser","red"),("winner","cyan")):
                if label in positions:
                    z,x = np.array(positions[label])-[183,235]+24
                    ax.scatter(x,z,s=55,edgecolors=colour,facecolors="none",lw=1.8)
            ax.plot(24,24,"+",color="black")
    axes[0,0].set_ylabel("Thickness  5–42 km")
    axes[1,0].set_ylabel("Dry / enclosed / marine")
    axes[2,0].set_ylabel("Elevation  ±6 km")
    fig.suptitle("2026    /    White ring follows donor 15284, red cross marks rupture    /    Below, red and cyan arrivals at black cross")
    fig.savefig(ROOT/"events.png",dpi=125)
    write_rows(ROOT/"events.csv",rows)


if __name__=="__main__":
    history = json.loads((BASE/"history.json").read_text())
    facet_controls(history)
    ocean(history)
    events()
