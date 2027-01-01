"""Exploratory frozen responses that motivated the positive platform trial.

These deliberately omit newly sampled crust and changes in sediment or cut.
Only the coupled histories are used for the decision.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

from coarse_world.horizon import write_rows
from coarse_world.tectonics import _triangular_mean
from inland_review import regions
from inland_views import load


def run(root):
    rows, traces = [],[]
    for s,site in [("355",(181,339)),("9319",(418,218))]:
        d = load(root/"control"/s,192)
        w = load(root/"regional"/s,0)
        with np.load(root/"regional"/s/"t0.npz") as data:
            b = data["basement_m"]
        ids = d["crust_id"]
        u = d["uplift_m"]
        r = gaussian_filter(np.clip((w["thickness_m"]-35000)/4000,0,1),
                            16000/2609,mode="wrap")
        thick = np.clip((d["thickness_m"]-u/.14-35000)/4000,0,1)

        def blur(a):
            return gaussian_filter(a,6,mode="wrap")

        exchange = thick*(blur(u*thick)-u*blur(thick))
        for variant,offset in (("none",b*0),("regional",b),("no_basin",(b+320*r)*950/1270),
                               ("platform",(b+320*r)*.55+220*r),("positive",np.maximum(0,b))):
            a = offset.ravel()[ids%ids.size]*(ids<ids.size)*np.exp(-u/2000-4*d["extension"])
            for k in ((0.,.5,.9) if variant in ("none","regional") else (0.,)):
                h = d["h"]+_triangular_mean(a,1)+k*exchange
                rows.append(dict(seed=s,trial=variant,exchange=k,**regions(h,1)[0]))
        key = load(root/"control"/s,96)["crust_id"][site]
        for arm in ("control","platform"):
            for t in (0,24,96,192):
                a = load(root/arm/s,t)
                cells = np.argwhere(a["crust_id"]==key)
                if cells.size:
                    i = tuple(cells[0])
                    traces.append(dict(seed=s,arm=arm,t=t,id=key,z=i[0],x=i[1],
                        **{k:a[k][i] for k in ("h","r","extension","uplift_m","sediment_m",
                                             "cut_m","support","lake_depth_m")}))
    write_rows(root/"screen.csv",rows)
    write_rows(root/"basins.csv",traces)


if __name__=="__main__":
    run(Path(sys.argv[1]))
