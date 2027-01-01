"""Separate original and tectonic contributions on saved controls."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from coarse_world.horizon import write_rows


def relief(h, n):
    return ndimage.maximum_filter(h, n, mode="wrap") - ndimage.minimum_filter(h, n, mode="wrap")


def diagnose(folder, steps):
    level = json.loads((folder/"config.json").read_text())["datum"]
    rows = []
    for step in steps:
        with np.load(folder/f"t{step}.npz") as d:
            h = d["elevation_m"]-level
            inland = ndimage.minimum_filter(h, 21, mode="wrap") > 0
            mid = (h>=800)&(h<1800)
            ranges = {f"r{n}":relief(h,n) for n in (5,11,25)}
            uplift = d["uplift_m"]
            arrays = dict(h=h, **ranges, thickness=d["thickness_m"], uplift=uplift,
                          extension=d["extension"], cut=d["cut_m"], sediment=d["sediment_m"],
                          active=d["belt_m"], massif=d["massif_m"])
            for k,m in dict(low=h<800,middle=mid,high=h>=1800,
                            quiet=(uplift<100)&(arrays["extension"]<.05),
                            front=mid&(ranges["r11"]>=1000),
                            gentle=mid&(ranges["r11"]<=600),
                            stretched=arrays["extension"]>.15).items():
                mask = m & inland
                count = mask.sum()
                if count:
                    rows.append(dict(t=step,zone=k,n=count,core=(d["seed_province"][mask]==2).sum(),
                        **{q:round(float(np.median(a[mask])),3) for q,a in arrays.items()}))
    return rows


if __name__=="__main__":
    root = Path(sys.argv[1])
    rows = [dict(seed=s,**row) for s in sys.argv[2:] for row in
            diagnose(root/"control"/s, (0,24,96,192))]
    write_rows(root/"probe.csv",rows)
