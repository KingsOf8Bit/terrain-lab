"""Summarize the ordinary runs and locate material cohorts in matched maps."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy import ndimage
from matplotlib.figure import Figure

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coasts_views import crop, read
from coasts_metrics import reduce4
from inland_views import panel, relief
from province_views import strip


def data(root,seed,arm,t=192):
    path = root/arm/seed
    with np.load(path/f"t{t}.npz") as a:
        d = {k:a[k] for k in ("elevation_m crust_id crust_type volcanic_m last_arc_step sediment_m "
                              "uplift_m subsidence_m marine plate_id belt_m cut_m").split() if k in a}
    d["h"] = d["elevation_m"]-json.loads((path/"config.json").read_text())["datum"]
    return d


def summary(root):
    rows = []
    for p in sorted((root/"analysis").glob("*/*")):
        m = read(p/"maps.csv")[-1]
        gates = [a for a in read(p/"gates.csv") if a["t"]=="192"]
        rivers = read(p/"rivers.csv")[0]
        b = read(p/"budget.csv")[0]
        rows.append(dict(seed=p.parent.name,arm=p.name,**m,
            shared=float(rivers["shared"])/float(rivers["q"]),gates=len(gates),
            closed=sum(a["open"]=="False" for a in gates),
            lost=sum(16-int(a["phases_open"]) for a in gates),**b))
    write_rows(root/"summary.csv",rows)


def centre(mask):
    density = ndimage.uniform_filter(mask.astype(float),9,mode="wrap")
    return np.unravel_index(np.where(mask,density,-1.).argmax(),mask.shape)


def plains(root):
    lines,rows = [],[]
    for s in ("355","9319","2026"):
        a,b = [data(root,s,"trap",t) for t in (96,192)]
        for kind,d in (("t96",a),("t192",b)):
            h,stock,sag = d["h"],d["sediment_m"],d["subsidence_m"]
            quiet = (sag>80)&(relief(h,7)<300)
            for group,mask in (("low",quiet&(abs(h)<200)&(stock>50)),
                               ("plain",quiet&(h>0)&(h<300)&(stock>20))):
                labels = wrapped_labels(mask,diagonal=False)
                body = labels==np.bincount(labels.ravel())[1:].argmax()+1
                site = centre(body)
                ids = d["crust_id"][body]
                comparison = a if d is b else b
                other = np.isin(comparison["crust_id"],ids)
                rows.append(dict(seed=s,step=kind,group=group,z=site[0],x=site[1],total=mask.sum(),
                    largest=body.sum(),present=other.sum(),wet=d["marine"][body].sum(),
                    other_wet=comparison["marine"][other].sum(),**{
                       prefix+k:np.median(field[k][select]) for prefix,field,select in
                       (("",d,body),("other_",comparison,other)) for k in
                       ("h","sediment_m","uplift_m","subsidence_m")}))
        # The last region above is the largest final low positive patch.
        base = data(root,s,"platform")
        lines.append([(f"{s}   /   M21",crop(base["h"],site),None),
                      ("Subsidence and trapping",crop(b["h"],site),None),
                      ("Deflection (m)",crop(sag,site),("inferno",0,350)),
                      ("Sediment (m)",crop(stock,site),("viridis",0,400))])
    write_rows(root/"plains.csv",rows)
    strip(root,"Low continental beds   •   250 km windows around the final sediment patches",
          "margins.png",lines)


def arcs(root):
    lines,rows = [],[]
    for s in ("355","9319","2026","4817"):
        base,b = (data(root,s,arm) for arm in ("platform","lead"))
        h,v = b["h"],b["volcanic_m"]
        rock = v*(b["crust_type"]==1)
        old = (rock>=500)&(b["last_arc_step"]<=180)&(h>0)
        site = centre(old)
        age = np.where(rock>0,192-b["last_arc_step"],np.nan)
        lines.append([(s+"   /   M21",crop(base["h"],site),None),
                      ("Mainland arcs and banks",crop(h,site),None),
                      ("Continental lava (m)",crop(rock,site),("inferno",0,1500)),
                      ("Quiet steps",crop(age,site),("viridis",0,100))])
        for z in range(4):
            for x in range(4):
                mean = reduce4(rock,z,x)
                dry = reduce4(h,z,x)>0
                old_mean = reduce4(rock*(age>=12),z,x)
                rows.append(dict(seed=s,z=z,x=x,centre_z=site[0],centre_x=site[1],
                                 peak=mean.max(),quiet_peak=old_mean.max(),
                                 dry_blocks=(dry&(old_mean>=500)).sum()))
    strip(root,"Continental remnants   •   250 km windows selected for old exposed centres",
          "centres.png",lines)
    write_rows(root/"old_centres.csv",rows)


def banks(root):
    a,b = [data(root,"2026",name) for name in ("platform","spread")]
    fig = Figure(figsize=(12,7),layout="constrained")
    axes = fig.subplots(2,3)
    rows = []
    for row,(arm,d) in enumerate((("M21",a),("Spread",b))):
        h,v = d["h"],d["volcanic_m"]
        site = 479,314
        panel(axes[row,0],crop(h,site,40),arm+"   /   wrapped bank")
        panel(axes[row,1],crop(h-v,site,40),"Subtract stock at fixed cut and sediment")
        panel(axes[row,2],crop(h,(95,349),36),"Neighbouring summits and channels")
        for x in range(284,345):
            i = 479,x
            rows.append(dict(arm=arm,x=x,z=479,**{k:d[k][i] for k in
                ("h","volcanic_m","last_arc_step","plate_id","crust_type","sediment_m")}))
    fig.suptitle("2026   •   oceanic bank at (314, 479) and volcanic trio")
    fig.savefig(root/"banks.png",dpi=125)
    write_rows(root/"bank.csv",rows)


if __name__=="__main__":
    root = Path(sys.argv[1])
    summary(root)
    plains(root)
    arcs(root)
    banks(root)
