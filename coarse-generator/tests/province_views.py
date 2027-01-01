"""Controlled regional plates and same-ID sections from saved M22 fields."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure
from scipy import ndimage

from coarse_world.connectivity import wrapped_labels
from coarse_world.drainage import connected
from coarse_world.horizon import write_rows
from coarse_world.water import distance_to_land
from coasts_metrics import reduce4
from inland_views import panel


def read(root, name, step):
    with np.load(root/"cases"/name/f"t{step}.npz") as a:
        return dict(a)


def strip(root,title,filename,lines):
    fig = Figure(figsize=(12,len(lines)*2.7),layout="constrained")
    axes = fig.subplots(len(lines),4,squeeze=False)
    for row,items in zip(axes,lines):
        for ax,(label,a,style) in zip(row,items):
            if style:
                im = panel(ax,a,label,dict(cmap=style[0],vmin=style[1],vmax=style[2]))
                fig.colorbar(im,ax=ax,orientation="horizontal",shrink=.78,pad=.03)
            else:
                panel(ax,a,label)
    fig.suptitle(title)
    fig.savefig(root/filename,dpi=130)


def sections(root, profiles):
    """Sections across belts and active to inactive volcanic transitions."""
    fig = Figure(figsize=(12,8),layout="constrained")
    axes = fig.subplots(3,2)
    colors = ("#295981","#c05536","#20756e","#9370b4")
    for ax,(title,key,pairs) in zip(axes.flat,[
            ("Host at docking and 102 steps later","elevation_m",
             [("belt",42),("folds",42),("belt",144),("folds",144)]),
            ("Cut into host bedrock","cut_m",[("belt",144),("folds",144)]),
            ("Continental arc before and after shutdown","elevation_m",
             [("mainland",28),("mainland",29),("mainland",80),("normal",80)]),
            ("Back-arc opening and flanks","elevation_m",
             [("intact",72),("backarc",24),("backarc",72)]),
            ("Hotspot trail and plateau","volcanic_m",[("hotspot",80),("plateau",80)]),
            ("Source age along both tracks","last_arc_step",[("hotspot",80),("plateau",80)])]):
        for color,(name,t) in zip(colors,pairs):
            line = [r for r in profiles if r["name"]==name and r["t"]==t]
            x = [r["x"] for r in line]
            y = [r[key] for r in line]
            if key=="last_arc_step":
                y = [t-step if step>0 else np.nan for step in y]
            ax.plot(x,y,color=color,label=f"{name}   t{t}",linewidth=1.65)
        ax.set_title(title,loc="left",fontsize=11)
        ax.set_xlabel("x  (cells)")
        ax.set_ylabel("Steps since supply" if key=="last_arc_step" else "Metres")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.17)
        ax.legend(frameon=False,fontsize=8,ncol=2)
    fig.savefig(root/"sections.png",dpi=138)


def ridge_counts(root):
    """Look for repeated, strike-parallel crests in the host frame."""
    from scipy.signal import find_peaks
    rows = []
    for t in (42,144):
        for name in ("belt","folds"):
            a = read(root,name,t)
            def host(k):
                return np.roll(a[k],-t,axis=0)[:,115:170]
            h = host("elevation_m")
            inside = np.s_[:,25:43]
            for prominence in (50,100):
                peaks = np.zeros_like(h,bool)
                for z,row in enumerate(h):
                    peaks[z,find_peaks(row,prominence=prominence)[0]] = True
                # One-cell drift along six successive rows is allowed.
                near = ndimage.maximum_filter(peaks,(1,3),mode="constant")
                aligned = peaks.copy()
                for d in range(1,6):
                    aligned &= np.roll(near,-d,0)
                rows.append(dict(name=name,t=t,prominence=prominence,crests=peaks.sum(),
                    multiple=(peaks.sum(1)>=2).sum(),aligned=aligned.sum(),
                    aligned_multiple=(aligned.sum(1)>=2).sum(),cut=host("cut_m")[inside].mean(),
                    across=np.std(np.diff(h[inside],2,axis=1)),
                    along=np.std(np.diff(h[inside],2,axis=0)),flow=host("runoff")[inside].max()))
    write_rows(root/"ridges.csv",rows)


def review(root):
    ridge_counts(root)
    lines = []
    for name in ("cape","slide"):
        a,b = [read(root,name,t) for t in (42,80)]
        # Put the two approaches in the same incoming frame.
        if name=="slide":
            for state in (a,b):
                for k,field in state.items():
                    state[k] = np.roll(field,-42,0)
        window = np.s_[:,44:172]
        lines.append([(name+"   /   t42",a["elevation_m"][window],None),
                      ("Contact class",a["boundary_type"][window],("tab10",0,9)),
                      ("Retained uplift (m)",b["uplift_m"][window],("inferno",0,2800)),
                      ("t80   /   connected sea",b["marine"][window],("Blues",0,1))])
    for name in ("intact","backarc"):
        a,b = [read(root,name,t) for t in (24,72)]
        window = np.s_[:,96:224]
        lines.append([(name+"   /   t24",a["elevation_m"][window],None),
                      ("Continental log stretch",b["extension"][window],("magma",0,.8)),
                      ("t72   /   terrain",b["elevation_m"][window],None),
                      ("Connected sea",b["marine"][window],("Blues",0,1))])
    strip(root,"Two approaches to one recess   •   independent forearc withdrawal below",
          "contacts.png",lines)
    profile,ids,channels = [],[],[]
    lines = []
    for name in ("belt","folds"):
        a = read(root,name,144)
        def region(k):
            return np.roll(a[k],-16,0)[24:104,106:186]
        lines.append([(name+"   /   t144",region("elevation_m"),None),
                      ("Cut (m)",region("cut_m"),("magma",0,450)),
                      ("log₁₀ runoff",np.log10(1+region("runoff")),("viridis",0,3)),
                      ("Incision multiplier",region("erodibility_ratio") if name=="folds"
                       else np.ones((80,80)),("coolwarm",.2,4.7))])
    strip(root,"M19 docking   •   same host after 102 quiet steps","layers.png",lines)
    for name,steps,z,span in (("belt",[24,42,144],64,(125,170)),("folds",[24,42,144],64,(125,170)),
                               ("normal",[28,29,80],88,(115,165)),("mainland",[28,29,80],88,(115,165)),
                               ("collision_arc",[28,42,80],88,(115,165)),
                               ("intact",[24,72],64,(110,210)),("backarc",[24,72],64,(110,210)),
                               ("hotspot",[48,80],48,(20,154)),("plateau",[24,80],48,(20,154))):
        for t in steps:
            a = read(root,name,t)
            start = z+t if name in ("belt","folds") else z
            for x in range(*span):
                cell = start%a["marine"].shape[0],x
                profile.append(dict(name=name,t=t,z=cell[0],x=x,**{k:a[k][cell] for k in
                    "crust_id elevation_m uplift_m belt_m extension volcanic_m last_arc_step cut_m sediment_m runoff marine".split()}))
            if name in ("belt","folds","mainland","collision_arc"):
                tracked = np.arange(142,147)+256*64 if z==64 else [88*256+135]
                for idx in tracked:
                    pos = np.where(a["crust_id"]==idx)
                    if len(pos[0]):
                        cell = pos[0][0],pos[1][0]
                        ids.append(dict(name=name,t=t,id=idx,x=cell[1],z=cell[0],
                            sea_distance=distance_to_land(a["marine"])[cell],
                            **{k:a[k][cell] for k in
                            "deformation_age elevation_m belt_m uplift_m volcanic_m volcanic_cut_m last_arc_step sediment_m cut_m runoff".split()}))
    sections(root,profile)
    write_rows(root/"profiles.csv",profile)
    write_rows(root/"parcels.csv",ids)
    lines = []
    sources = np.load(root/"sources.npz")
    for t in (16,48,96):
        a = read(root,"trap",t)
        window = np.s_[0:96,144:240]
        lines.append([(f"t{t}   /   terrain",a["elevation_m"][window],None),
                      ("Subsidence (m)",a["subsidence_m"][window],("inferno",0,300)),
                      ("Sediment (m)",a["sediment_m"][window],("viridis",0,100)),
                      ("Sea depth (m)",np.where(a["marine"],-a["elevation_m"],0.)[window],("Blues",0,350))])
    lines.append([(k, sources[k][window],("inferno",0,60)) for k in ("source","capture")]+
                 [(name+"   /   t96",read(root,name,96)["elevation_m"][window],None) for name in ("settling","sag")])
    strip(root,"Low margin   •   cumulative plume sources and extra capture in cell metres below",
          "plain.png",lines)
    for name in ("coast","settling","sag","trap","graded"):
        for t in (0,16,32,48,96):
            a = read(root,name,t)
            h = a["elevation_m"]
            land = wrapped_labels(h>0)
            for z,x in ((6,201),(38,207),(62,211)):
                line = h[z,180:x]
                core = land[z,177]
                # Measure the longest continuous marine reach between
                # the mainland and each original outcrop along the section.
                wet = a["marine"][z,180:x]
                labels,_ = ndimage.label(wet)
                channels.append(dict(name=name,t=t,z=z,x=x,high=h[z,x],attached=land[z,x]==core,
                    dry_size=(land==land[z,x]).sum() if land[z,x] else 0,
                    width=np.bincount(labels)[1:].max(initial=0),
                    deepest=-line[wet].min(initial=0.),sag=a["subsidence_m"][z,x] if "subsidence_m" in a else 0.,
                    stock=a["sediment_m"][z,x]))
    write_rows(root/"channels.csv",channels)
    lines = []
    for name,t,end in (("mainland",28,80),("spread",24,64),("hotspot",48,80),("plateau",24,80)):
        a,b = [read(root,name,j) for j in (t,end)]
        def crop(field):
            if name=="mainland":
                return field[36:124,88:176]
            return np.roll(field,36,axis=1)[:,:96] if name=="spread" else field
        lines.append([(name+f"   /   t{t}",crop(a["elevation_m"]),None),
                      (f"t{end}   /   terrain",crop(b["elevation_m"]),None),
                      ("Retained rock (m)",crop(b["volcanic_m"]),("inferno",0,700 if name=="mainland" else 5500)),
                      ("Last supply step",crop(b["last_arc_step"]),("viridis",0,t))])
    strip(root,"After shutdown   •   continental arc, island bank and mantle trials","remnants.png",lines)
    phases = []
    for name,t in (("mainland",80),("hotspot",80),("plateau",80),("islands",64),("spread",64),
                   ("trap",96),("backarc",72),("cape",80),("slide",80)):
        a = read(root,name,t)
        for z in range(4):
            for x in range(4):
                h = reduce4(a["elevation_m"],z,x)
                v = reduce4(a["volcanic_m"],z,x)
                land = wrapped_labels(h>0)
                sea = connected(h,0.,reduce4(a["seeds"],z,x)>0)
                i = {"cape":(64,120),"slide":(106,120),"backarc":(64,162)}.get(name)
                phases.append(dict(name=name,z=z,x=x,dry=(h>0).sum(),bodies=land.max(),
                    peak_rock=v.max(),access=sea[(i[0]+z)//4,(i[1]+x)//4] if i else None))
    write_rows(root/"case_phases.csv",phases)


if __name__=="__main__":
    review(Path(sys.argv[1]))
