"""Trace same material across shape variants and quantify periodic edge runs."""
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from coarse_world.epochs import paths
from coarse_world.horizon import write_rows
from load_metrics import ROOT, folder, history, level
from stock_atlas import parts

M11 = Path("../runs/m11")
SITES = dict(facet=[(440,131),(440,132),(440,134)],band=[(430,216),(430,217)],
             coast=[(131,147),(131,148)],belt=[(160,300),(161,300)])


def verify():
    rows = []
    for t in (0,24,96,192):
        with np.load(folder("after",2026)/f"t{t}.npz") as a, np.load(folder("replay",2026)/f"t{t}.npz") as b:
            for key in sorted((set(a.files)&set(b.files))-{"repair"}):
                np.testing.assert_array_equal(a[key],b[key])
                rows.append(dict(t=t,field=key,equal=True))
    write_rows(ROOT/"replay.csv",rows)


def history_trace():
    path = paths(history("after",2026))
    rows = []
    for t in range(165,193):
        with np.load(M11/f"2026/daily/step{t}.npz") as data:
            w = dict(data)
        for name,owner in (("belt",1),("coast",4)):
            for side,pair in enumerate(SITES[name]):
                z,x = pos = tuple((pair+(path[t,owner]-path[-1,owner])[::-1])%512)
                assert w["crust_id"][pos]==(np.array(pair)-path[-1,owner,::-1])[0]%512*512+(pair[1]-path[-1,owner,0])%512
                row = dict(feature=name,side=side,t=t,z=z,x=x)
                for key in ("crust_id","plate_id","birth_source","age_steps","crust_type","thickness_m",
                            "extension","uplift_m","thickening_m","boundary_type","repair","e","belt_m","arc_m","trench_m"):
                    row[key] = w[key][pos]
                for label,code in (("opening",2),("collision",3)):
                    q = np.argwhere(w["boundary_type"]==code)
                    delta = (q-pos+256)%512-256
                    r = abs(delta).max(axis=1)
                    row[label+"_distance"] = r.min()
                    row[label+"_z"],row[label+"_x"] = q[r.argmin()]
                rows.append(row)
    write_rows(ROOT/"land-history.csv",rows)


def runs(mask,axis):
    # Count all faces in uninterrupted runs of at least eight on a torus.
    keep = mask.copy()
    for n in range(1,8):
        keep &= np.roll(mask,n,axis)
    good = np.logical_or.reduce([np.roll(keep,-n,axis) for n in range(8)])
    return good.sum()


def measures(arm,w,d):
    u,h,e = w["uplift_m"],w["thickness_m"],w["elevation_m"]
    floor,rock = w["birth_source"]==1,w["crust_type"]==1
    rows = []
    for axis in (0,1):
        for lag in (1,2):
            def other(a):
                return np.roll(a,-lag,axis)
            same = w["plate_id"]==other(w["plate_id"])
            eligible = floor & other(floor) & same & (w["age_steps"]!=other(w["age_steps"]))
            for label,field,valid,threshold in (("repeat",h,eligible,0),("ocean_e",e,eligible,200),
                    ("coast",(e>d).astype(int),np.ones_like(same),0),
                    ("uplift",u,same & rock & other(rock),500),("land_e",e,same & rock & other(rock),500)):
                diff = other(field)-field
                hit = valid & ((diff==0) if label=="repeat" else (abs(diff)>threshold))
                groups = [hit] if label=="repeat" else [hit & (diff>0),hit & (diff<0)]
                rows.append(dict(arm=arm,axis=axis,lag=lag,measure=label,eligible=valid.sum(),
                                 count=hit.sum(),aligned=sum(runs(mask,1-axis) for mask in groups),
                                 rms=np.sqrt(np.mean(diff[valid]**2))))
    return rows


def compare():
    records,incidence = [],[]
    arms = ("replay","local","process","taper","ridge")
    tiles = {}
    d = level("after",2026)
    for arm in arms:
        with np.load(folder(arm,2026)/"t192.npz") as data:
            w = dict(data)
        if arm=="process":
            reference = w
        if arm=="ridge":
            for k in ("birth_source","age_steps","plate_id","crust_id","repair","boundary_type"):
                print("Changed by ridge supply",k,np.sum(w[k]!=reference[k]))
        contributions = parts(w)
        np.testing.assert_allclose(sum(contributions.values()),w["elevation_m"],atol=1e-8)
        incidence.extend(measures(arm,w,d))
        for name,points in SITES.items():
            for i,p in enumerate(points):
                row = dict(arm=arm,feature=name,side=i,z=p[0],x=p[1])
                for k in ("crust_id","age_steps","plate_id","birth_source","thickness_m","uplift_m",
                          "extension","thickening_m","repair","boundary_type","elevation_m"):
                    row[k] = w[k][p]
                birth,site = divmod(row["crust_id"],512**2)
                z,x = divmod(site,512)
                row.update(birth=birth,bz=z,bx=x,old_supply_z=(z+birth)%512,old_supply_x=(x-birth)%512)
                row.update({k+"_component":v[p] for k,v in contributions.items()})
                records.append(row)
            z,x = points[0]
            delta = np.arange(-36,37)
            tile = np.ix_((z+delta)%512,(x+delta)%512)
            tiles[name,arm] = {k:w[k][tile] for k in ("elevation_m","thickness_m","age_steps","uplift_m","extension")}
    write_rows(ROOT/"edges.csv",records)
    write_rows(ROOT/"incidence.csv",incidence)
    fig = Figure(figsize=(15,12),layout="constrained")
    axes = fig.subplots(4,5)
    for a,(name,before,after,field,low,high) in zip(axes,[
            ("facet","process","ridge","thickness_m",5900,8100),
            ("band","process","ridge","thickness_m",5900,8100),
            ("coast","replay","taper","extension",0,1),
            ("belt","replay","local","uplift_m",0,3200)]):
        sea = name in ("facet","band")
        for ax,(arm,k) in zip(a,[(before,field),(after,field),(before,"elevation_m"),(after,"elevation_m"),
                                  (before,"age_steps" if sea else "thickness_m")]):
            tile = tiles[name,arm]
            v = tile[k]
            lo,hi = (low,high) if k==field else ((-4600,-2000) if sea else (-1200,4000))
            if ax==a[-1]:
                lo,hi = (0,192) if sea else (18000,60000)
            ax.imshow(v,interpolation="nearest",cmap="viridis" if k!="elevation_m" else "terrain",vmin=lo,vmax=hi)
            if not sea and k=="elevation_m" and v.min()<d<v.max():
                ax.contour(v,levels=[d],colors="k",linewidths=.7)
            ax.plot(36,36,"o",ms=10,mec="white",mfc="none")
            ax.set_title(f"{name}   {arm}   {k}",fontsize=10)
            ax.set_axis_off()
    fig.suptitle("Same 73 × 73 cells at t=192    •    raw values, nearest pixel    •    white ring marks sample")
    fig.savefig(ROOT/"edges.png",dpi=155)


if __name__=="__main__":
    verify()
    history_trace()
    compare()
