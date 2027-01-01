"""Collect the phase, guardrail and same-footprint comparisons."""
from pathlib import Path
import sys

import numpy as np
from coarse_world.horizon import write_rows
from inland_views import choose, load, relief


def rows(p,key):
    return np.genfromtxt(p/(key+".csv"),names=True,delimiter=",",dtype=None,encoding="utf8",ndmin=1)


def run(root,seeds):
    table, patches, pools = [],[],[]
    for s in seeds:
        out = root/"analysis"/s
        _,mask = choose(load(root/"platform"/s,192))
        for arm in (["control","platform"] if s=="2026" else ["control","basement","regional","platform"]):
            p = out/arm
            m = rows(p,"maps")[-1]
            coast = rows(p,"coast")[-1]
            phases = rows(p,"phases")
            gates = rows(p,"gates")
            ends = gates[gates["t"]==192]
            b = rows(p,"budget")[-1]
            v = rows(p,"volcano")[-1]
            table.append(dict(seed=s,arm=arm,seconds=b["seconds"],**{k:m[k] for k in
                ("mid","median","gentle","largest","broad","steep","dry","marine","grooves",
                 "high_lakes","changed_sink")}, near=m["nearby"]/m["major"],
                reduced_min=phases["broad"].min(),reduced_max=phases["broad"].max(),
                gates=len(ends),closed=(gates["open"]==False).sum(),
                lost_phases=sum(16-int(r) for r in ends["phases_open"]),
                **{k:coast[k] for k in ("platform","small","medium","groups","direct_volcanic")},
                stock=b["stock"],export=b["offshore"],sediment_error=b["error"],
                built=v["built"],volcanic_error=v["error"]))
            if arm not in ("platform","control"):
                continue
            d = load(root/arm/s,192)
            r = rows(out,"footprint")
            q = r[r["arm"]==arm]["largest"]
            wet = d["lake_depth_m"]>0
            patches.append(dict(seed=s,arm=arm,area=mask.sum(),mean_height=d["h"][mask].mean(),
                **{f"range{n}":np.median(relief(d["h"],n)[mask]) for n in (5,11,25)},
                lake=(mask&wet).sum(),deep=(mask&(d["lake_depth_m"]>1)).sum(),
                low_overlap=q.min(),high_overlap=q.max(),median_overlap=np.median(q)))
            for k in np.unique(d["basin"][mask&wet]):
                if k<0:
                    continue
                bed = d["basin"]==k
                pools.append(dict(seed=s,arm=arm,basin=k,in_patch=(bed&wet&mask).sum(),
                    area=bed.sum(),wet=(bed&wet).sum(),overflow=d["overflow"][bed].sum(),
                    depth=d["lake_depth_m"][bed].max(),stock=d["sediment_m"][bed].sum()))
    write_rows(root/"summary.csv",table)
    write_rows(root/"patches.csv",patches)
    if pools:
        write_rows(root/"pools.csv",pools)


if __name__=="__main__":
    run(Path(sys.argv[1]),sys.argv[2:])
