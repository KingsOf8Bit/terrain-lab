"""Late patches, contact flux and profiles in the corrected hierarchy runs."""
import json
from time import perf_counter

from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
import numpy as np
from scipy.ndimage import maximum_filter

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from sweep_coverage import ROOT, history, read, reduce


def patch():
    folder=ROOT/"after/2026"
    with np.load(folder/"t192.npz") as w:
        rock=w["crust_type"]
        age=w["age_steps"]
        source=w["birth_source"]
        e=w["elevation_m"]
        rows=[]
        edges=np.zeros_like(rock,bool)
        for axis in (0,1):
            other=lambda a:np.roll(a,-1,axis)
            ocean=(rock==0)&(other(rock)==0)
            step=ocean&(abs(age-other(age))>=40)
            edges |= step | np.roll(step,1,axis)
            for region in (ocean,step,step&(abs(e-other(e))>=500)):
                shares={}
                for k,m in (("repair_birth",source==3),("spread_birth",source==1),
                            ("initial",source==0),("breakup",source==2),
                            ("active",w["active"]>0),("repair_site",w["repair"]>0),
                            ("opening",w["opening"]>0)):
                    shares[k]=np.mean((m|other(m))[region])
                rows.append(dict(axis="zx"[axis],subset=("ocean","age","age_depth")[len(rows)%3],
                                 edges=region.sum(),source_change=np.mean((source!=other(source))[region]),
                                 plate_change=np.mean((w["plate_id"]!=other(w["plate_id"]))[region]),**shares))
        fig=Figure(figsize=(16,10.8),layout="constrained")
        axes=fig.subplots(2,3)
        for ax,(data,title,style) in zip(axes.flat,(
            (e,"Elevation · m",elevation_style(0)),
            (age,"Crust age · model units",dict(cmap="magma",vmin=0,vmax=550)),
            (source,"Origin · 0 initial, 1 spread, 2 breakup, 3 repair, 4 stretch",
             dict(cmap=ListedColormap(["#314361","#54b7c0","#78c759","#ef5846","#e8c98a"]),vmin=-.5,vmax=4.5)),
            *((w[k],title,dict(cmap="viridis",vmin=0,vmax=12)) for k,title in (
              ("opening","Opening"),("active","Subduction"),("repair","Numerical repair"))))):
            im=draw_map(ax,data,title,**style)
            if ax not in axes[0,:2]:
                z,x=np.where(edges)
                ax.scatter(x,z,s=.07,color="white",alpha=.66,linewidths=0)
            fig.colorbar(im,ax=ax,orientation="horizontal",shrink=.8,pad=.02)
        fig.suptitle("2026   /   t 192   /   White marks ocean age jumps ≥40   /   Lower row counts event sites during t 97–192")
        fig.savefig(ROOT/"patch.png",dpi=155)
        write_rows(ROOT/"patch.csv",rows)


def flux():
    b=read(ROOT/"after/2026","budget")
    t=np.arange(1,len(b)+1)
    fig=Figure(figsize=(13,8),layout="constrained")
    axes=fig.subplots(3,sharex=True)
    rows=[]
    for ax,label,fields in zip(axes,("Event sites","Thickness sum (million m)","Numerical samples"),
                (("active_sites","collision_sites","opening_sites"),
                 ("subducted_thickness_m","collision_thickness_m","ocean_created_m"),
                 ("numerical_fills","numerical_removals"))):
        for k in fields:
            series=np.array([r[k] for r in b])
            ax.plot(t,series/(1e6 if k.endswith("_m") else 1),lw=1.2,label=k)
            for j in range(24,len(b),24):
                rows.append(dict(metric=k,turn=j,previous=series[j-1],first=series[j],
                    mean_next_five=series[j+1:j+6].mean(),jump=series[j]-series[j-1]))
        ax.legend(ncol=3,fontsize=8,loc="upper right")
        ax.set_ylabel(label)
        for j in range(24,len(b),24):
            ax.axvline(j+.5,ls=":",lw=1.1,color="#333344")
        ax.set_xlim(1,192)
    axes[-1].set_xlabel("End of interval in model units")
    fig.suptitle("2026   /   New velocities apply after each dotted line   /   Flux per unit time and unit cell area")
    fig.savefig(ROOT/"flux.png",dpi=128)
    write_rows(ROOT/"turns.csv",rows)


def profiles(seed):
    with np.load(ROOT/f"after/{seed}/t192.npz") as data:
        w=dict(data)
        gain=w["uplift_m"]/.14
        thick=w["thickness_m"]
        fresh=w["thickening_m"]
        # Largest connected strong uplift, PCA in the nearest periodic image.
        labels=wrapped_labels(gain>=10000)
        mask=labels==(1+np.bincount(labels.ravel())[1:].argmax())
        pts=np.argwhere(mask)
        shape=np.array(mask.shape)
        ctr=np.angle(np.exp(2j*np.pi*pts/shape).mean(axis=0))*shape/(2*np.pi)
        offsets=(pts-ctr+shape/2)%shape-shape/2
        dirs=np.linalg.eigh(np.cov(offsets.T))[1].T
        centre=pts[(offsets**2).sum(axis=1).argmin()]
        t=np.arange(-100,101)
        fig=Figure(figsize=(15,8),layout="constrained")
        axes=fig.subplot_mosaic([["map","across","along"],["map","short","long"]])
        draw_map(axes["map"],w["elevation_m"],f"Seed {seed}   /   t 192",**elevation_style(0))
        rows=[]
        for vec,key,lower,color in zip(dirs,("across","along"),("short","long"),("#f43263","#45fff2")):
            z,x=(np.rint(centre+t[:,None]*vec).astype(int)%shape).T
            axes["map"].scatter(x,z,s=4,c=color,label=key,linewidths=0)
            ax=axes[key]
            for data,name in ((w["elevation_m"],"Elevation"),(w["uplift_m"],"Collision uplift"),
                              (w["belt_m"]+w["arc_m"],"Slab belt / arc")):
                ax.plot(t,data[z,x],label=name,lw=1.2)
            ax.set(title=key.capitalize()+" belt",ylabel="m",ylim=(-6000,6500))
            ax.legend(fontsize=8)
            ax=axes[lower]
            for data,name in ((gain,"Retained gain"),(fresh,"New thickening"),(thick,"Thickness")):
                ax.plot(t,data[z,x]/1000,lw=1.3,label=name)
            ax.legend(fontsize=8,loc="upper left")
            ax.set(xlabel="Offset (cells)",ylabel="km",ylim=(-1,68))
            for r,iz,ix in zip(t,z,x):
                rows.append(dict(direction=key,offset=r,z=iz,x=ix,thickening_m=gain[iz,ix],
                                 **{k:w[k][iz,ix] for k in ("uplift_m","thickness_m","elevation_m",
                                  "belt_m","arc_m","deformation_age","collision")},added_m=fresh[iz,ix]))
        axes["map"].legend()
        fig.savefig(ROOT/f"profiles-{seed}.png",dpi=125)
        write_rows(ROOT/f"profiles-{seed}.csv",rows)
        cap=np.minimum(65000-thick,.55*(thick-gain)-gain)
        return dict(seed=seed,cells=mask.sum(),near_cap=(cap[mask]<1).mean(),
            latest_100=(fresh[mask]>=100).mean(),recent_contact=(w["collision"][mask]>0).mean(),
            near_recent_contact=(maximum_filter(w["collision"],size=23,mode="wrap")[mask]>0).mean(),
            median_gain_m=np.median(gain[mask]),max_gain_m=gain[mask].max(),
            median_elevation=np.median(w["elevation_m"][mask]))


if __name__=="__main__":
    start=perf_counter()
    plan=json.loads((ROOT/"plan.json").read_text())
    matched=[ROOT/"matched"/arm/"61" for arm in ("before","after")]
    u,v=map(history,matched)
    assert all(a["velocity_xz"]==b["velocity_xz"] for a,b in zip(u["states"],v["states"]))
    write_rows(ROOT/"matched/coverage.csv",[r for folder in matched
        for r in reduce(folder,61,folder.parent.name,plan)[0]])
    patch()
    flux()
    write_rows(ROOT/"belts.csv",[profiles(seed) for seed in plan["long"]])
    print("Secondary audit seconds",perf_counter()-start)
