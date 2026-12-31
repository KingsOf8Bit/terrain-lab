"""Select dense segments by rupture age, independent of the response size."""
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure
from scipy.spatial import cKDTree

from coarse_world.render import elevation_style
from coarse_world.horizon import write_rows
from coarse_world.tectonics import _triangular_mean
from margin_worlds import PLAN, read


def examples(rows):
    # Two age quartiles. Pick the best sampled stretch in each, not the
    # most favorable change in shelf width. One center per regional view.
    for label,part in zip(("younger","older"),(rows[rows["age"]<=np.percentile(rows["age"],25)],
                                              rows[rows["age"]>=np.percentile(rows["age"],75)])):
        sites = np.column_stack((part["z"],part["x"]))
        tree = cKDTree(sites,boxsize=(PLAN["nz"],PLAN["nx"]))
        count = tree.query_ball_point(sites,10,return_length=True)
        yield label,part[count.argmax()]


def regional(folder,seed,w,base,datum,rows):
    fig = Figure(figsize=(14,8.5),layout="constrained")
    grid = fig.add_gridspec(2,4,width_ratios=[1,1,1,1.7])
    data = []
    for i,(label,r) in enumerate(examples(rows)):
        z,x,dz,dx = (int(r[k]) for k in ("z","x","dz","dx"))
        nz,nx = base.shape
        offset = np.arange(-48,49)
        crop = (z+offset[:,None])%nz,(x+offset)%nx
        end = 8
        steps = np.arange(min(int(r["start"])-4,-16),end+1)
        ray = (z+dz*steps)%nz,(x+dx*steps)%nx
        dist = steps*np.hypot(dz,dx)
        candidate = w["elevation_m"]-datum
        for j,(title,field) in enumerate((("M13",base),("Passive",candidate),("Support (m)",w["margin_support_m"]))):
            ax = fig.add_subplot(grid[i,j])
            style = elevation_style(0) if j<2 else dict(cmap="magma",vmin=0,vmax=900)
            image = ax.imshow(field[crop],interpolation="nearest",**style)
            ax.set_title(title,loc="left",fontsize=11)
            ax.set_xticks([])
            ax.set_yticks([])
            if j==0:
                ax.set_ylabel(f"{label.capitalize()}   •   {int(r['age'])} steps since breakup")
            if j==2:
                ax.plot(48+dx*steps,48+dz*steps,c="white",lw=1)
                ax.plot(48,48,"o",mfc="none",mec="white",ms=7)
                fig.colorbar(image,ax=ax,orientation="horizontal",shrink=.9,pad=.04)
        ax = fig.add_subplot(grid[i,3])
        ax.plot(dist,base[ray],color="#983e20",label="M13",lw=2.5)
        ax.plot(dist,candidate[ray],color="#087d83",label="Passive",lw=1.8)
        ax.axvline(0,c="#453256",ls=":",label="Breakup floor")
        for v in (0,-250,-2000):
            ax.axhline(v,c="#787878",lw=.65,alpha=.5)
        ax.set(xlabel="Seaward distance (cells)",ylabel="Elevation above datum (m)",
               title=f"Center (z, x) = ({z}, {x})",ylim=(-5500,4500))
        ax.legend(loc="lower left",fontsize=8)
        for k,pt in enumerate(zip(*ray)):
            data.append(dict(seed=seed,segment=label,center_z=z,center_x=x,distance=dist[k],
                             z=pt[0],x=pt[1],base=base[pt],candidate=candidate[pt],
                             **{name:w[name][pt] for name in ("crust_type","plate_id","crust_id",
                                "birth_source","age_steps","thickness_m","extension","last_rupture",
                                "margin_heat","expressed_heat","margin_support_m","thickening_m","trench_m")}))
    fig.suptitle(f"Seed {seed}    /    t = 192    /    matched 97 × 97 regions    /    datum {datum:.2f} m")
    fig.savefig(folder/f"regions-{seed}.png",dpi=130)
    return data


def material(w,old,rows,seed):
    # Sample distinct continental IDs at the edge, holding the event fixed.
    before = {int(v):i for i,v in enumerate(old["crust_id"].ravel())}
    # Ocean cooling enters even continental elevation in the support kernel.
    thermal = [_triangular_mean((a["crust_type"]==0)*2600*np.exp(-a["age_steps"]/75),1)
               for a in (old,w)]
    def neighbors(state,pt):
        dz,dx = np.mgrid[-2:3,-2:3]
        nz,nx = state["crust_id"].shape
        return state["crust_id"][(pt[0]+dz)%nz,(pt[1]+dx)%nx]
    tracked = []
    for r in rows[np.unique(rows["id"],return_index=True)[1]]:
        key = int(r["id"])
        if key not in before or r["age"]<120:
            continue
        prev = np.unravel_index(before[key],old["crust_id"].shape)
        now = tuple(int(r[k]-r["d"+k])%n for k,n in zip(("z","x"),w["crust_id"].shape))
        assert w["crust_id"][now]==key
        if old["last_rupture"][prev]!=w["last_rupture"][now]:
            continue
        d = dict(seed=seed,id=key,thermal96=thermal[0][prev],thermal192=thermal[1][now],
                 same_neighbors=int(np.array_equal(neighbors(old,prev),neighbors(w,now))))
        for step,at,a in ((96,prev,old),(192,now,w)):
            d[f"z{step}"],d[f"x{step}"] = at
            for k in ("extension","thickness_m","margin_heat","margin_support_m","elevation_m","last_rupture"):
                d[f"{k}{step}"] = a[k][at]
            d[f"base{step}"] = a["elevation_m"][at]-a["margin_support_m"][at]
        d["stable_rock"] = int(abs(d["extension192"]-d["extension96"])<1e-8 and
                               abs(d["thickness_m192"]-d["thickness_m96"])<1)
        d["stable"] = int(d["stable_rock"] and abs(d["base192"]-d["base96"])<10)
        tracked.append(d)
    return tracked


def summarize(data):
    for seed in (*PLAN["seeds"],0):
        q = data[data["seed"]==seed] if seed else data
        for label,age in (("all",q["age"]>=24),("24-71",q["age"]<72),
                          ("72-119",(q["age"]>=72)&(q["age"]<120)),("120+",q["age"]>=120),
                          ("resolved",(q["old_shelf_cells"]>=3)&(q["new_shelf_cells"]>=3))):
            r = q[age]
            if not len(r):
                continue
            out = dict(seed=seed,ages=label,n=len(r),median_support=np.median(r["edge_delta"]),
                       median_shore_lift=np.median(r["shore_delta"]),
                       lost_deep=np.isnan(r["new_deep"]).sum())
            for name in ("shelf","deep","mean_depth","slope_length","shore","break_depth","floor_depth"):
                a,b = r["old_"+name],r["new_"+name]
                out[name+"_before"]=np.nanmedian(a)
                out[name+"_after"]=np.nanmedian(b)
                out[name+"_shift"]=np.nanmedian(b-a)
                out[name+"_up1"]=np.sum(b-a>=1)
                out[name+"_down1"]=np.sum(b-a<=-1)
            for arm in ("old","new"):
                out[arm+"_resolved"]=(r[arm+"_shelf_cells"]>=3).sum()
                out[arm+"_q90"]=np.nanpercentile(r[arm+"_shelf"],90)
            yield out


if __name__=="__main__":
    root = Path(sys.argv[1])
    rows = np.genfromtxt(root/"rays.csv",delimiter=",",names=True)
    views, ids = [],[]
    for seed in PLAN["seeds"]:
        f = root/"passive"/str(seed)
        w = read(f,192)
        d = json.loads((f/"metadata.json").read_text())["sea_level_m"]
        chosen = rows[rows["seed"]==seed]
        if len(chosen):
            base = read(Path(PLAN["baseline"])/str(seed),192)["elevation_m"]-d
            views.extend(regional(root,seed,w,base,d,chosen))
            ids.extend(material(w,read(f,96),chosen,seed))
    write_rows(root/"regional.csv",views)
    write_rows(root/"tracked.csv",ids)
    write_rows(root/"summary.csv",list(summarize(rows)))
