"""Compare 2026 native fields and every alignment of a common 128² period."""
from pathlib import Path
import sys
import json

import numpy as np
from matplotlib.figure import Figure
from scipy.spatial import cKDTree

from coarse_world.connectivity import wrapped_labels
from coarse_world.drainage import connected
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coasts_views import crop
from geography_metrics import gateways
from inland_views import panel
from province_review import ledger, screen

TRIO = [(78,357),(93,349),(110,342)]


def reduce(a,k,z,x):
    nz,nx = a.shape
    return np.roll(a,(z,x),(0,1)).reshape(nz//k,k,nx//k,k).mean((1,3))


def evaluate(root):
    out = root/"resolution"
    out.mkdir(exist_ok=True)
    figure = Figure(figsize=(12,6),layout="constrained")
    axes = figure.subplots(2,4)
    native,phases,peaks,openings = [],[],[],[]
    for row,arm in enumerate(("platform","fine")):
        path = root/arm/"2026"
        hist = json.loads((path/"history.json").read_text())
        d,stats,labels,sites,groups = screen(path,192)
        h = d["h"]
        n = h.shape[0]
        assert n*hist["pitch"]==1335840
        scale = n/512
        motion = np.array([r["velocity_xz"] for r in hist["states"][:-1]]).cumsum(0)
        if row==0:
            baseline = motion
        error = abs(motion-baseline*scale).max()
        assert error<=.5
        native.append(dict(n=n,seconds=hist["runtime_s"],pitch=hist["pitch"],path_error=error,
                           **stats,**ledger(path)))
        def point(a):
            return tuple(np.floor((np.array(a)+.5)*scale).astype(int))
        if row==0:
            anchors = [((p["z"],p["x"]),p["diameter"]) for p,_ in gateways(h,d["marine"],1)[0]]
        # The same three summits can move away from their original cells.
        # Measure overlap of the local native islands separately from
        # sampling the exact three M21 coordinates.
        islands = [p for p in sites if p["kind"]=="volcanic"]
        tree = cKDTree([(p["z"],p["x"]) for p in islands],boxsize=h.shape)
        distance,ids = tree.query([point(site) for site in TRIO])
        assert max(distance)<=5*scale and len(set(ids))==3
        group = {islands[j]["id"] for j in ids}
        k = n//128
        for size,shifts in ((1,range(1)),(k,range(k))):
            for z in shifts:
                for x in shifts:
                    bed = reduce(h,size,z,x)
                    sea = connected(bed,0.,reduce(d["seeds"],size,z,x)>0)
                    main = wrapped_labels(bed<=0,diagonal=False)
                    largest = np.argmax(np.bincount(main.ravel())[1:])+1
                    water = main==largest
                    _,width,depth = gateways(bed,water,size/scale)
                    land = wrapped_labels(bed>0)
                    def index(site):
                        return tuple((np.array(point(site))+[z,x])//size%len(bed))
                    key = dict(n=n,block=size,z=z,x=x)
                    for j,(site,diameter) in enumerate(anchors,1):
                        i = index(site)
                        openings.append(dict(**key,gate=j,anchor_z=site[0],anchor_x=site[1],
                                             wet=sea[i],main=water[i],width=width[i],sill=depth[i]))
                    cover = np.roll(land.repeat(size,0).repeat(size,1),(-z,-x),(0,1))
                    wet = (labels>0)&(cover>0)
                    stride = land.max()+1
                    link = np.unique(labels[wet]*stride+cover[wet])
                    parents = np.bincount(link%stride,minlength=stride)
                    retained = []
                    bodies = set()
                    for p in sites:
                        if p["kind"]!="volcanic":
                            continue
                        children = link[link//stride==p["id"]]%stride
                        if p["id"] in group:
                            hits = set(children)-bodies
                            if hits:
                                bodies.add(min(hits))
                        separate = bool((parents[children]==1).any())
                        retained.append((p["area"]/scale**2,separate))
                        peaks.append(dict(**key,peak_z=p["z"],peak_x=p["x"],area=p["area"],
                                          area512=p["area"]/scale**2,separate=separate))
                    trio = {land[index(site)] for site in TRIO}-{0}
                    phases.append(dict(**key,fixed=len(trio),trio=len(bodies),volcanic=len(retained),
                        small=sum(4<=a<16 for a,_ in retained),
                        small_hits=sum(4<=a<16 and b for a,b in retained),
                        separate=sum(b for a,b in retained),medium=sum(a>=16 and b for a,b in retained)))
                    if not z+x:
                        clean_map(bed,0.,out/f"n{n}-block{size}.png")
                        for col,(site,title) in enumerate([((95,349),"Volcanic trio"),((145,221),"Strait")]):
                            panel(axes[row,2*col+(size>1)],crop(bed,index(site),round(40*scale/size)),
                                  f"{title}   /   {n} → {len(bed)}")
    for key,rows in (("native",native),("gates",openings),("phases",phases),("peaks",peaks)):
        write_rows(out/f"{key}.csv",rows)
    figure.suptitle("2026   •   same extent and starting blocks   /   unshifted means")
    figure.savefig(out/"alignments.png",dpi=135)


if __name__=="__main__":
    evaluate(Path(sys.argv[1]))
