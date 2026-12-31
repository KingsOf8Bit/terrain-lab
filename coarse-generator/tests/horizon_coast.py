"""Use the same physical arrays in every fixed-datum arm."""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np
from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.water import ocean_draw, calibrate, marine_mask, distance_to_land

ROOT = Path("../runs/m9")


def coasts(elevation, datum):
    land = elevation > datum
    marine = marine_mask(elevation, datum)
    ranks = sorted(np.bincount(wrapped_labels(land).ravel())[1:].tolist(),reverse=True)
    d = distance_to_land(land)[marine]
    stats = np.percentile(d,[10,50,90,100]) if len(d) else np.full(4,np.nan)
    return dict(datum=datum, dry=land.mean(), marine=marine.mean(), enclosed=(~land & ~marine).mean(),
                land_ranks=" ".join(map(str,ranks)), land_count=len(ranks),
                largest_share=ranks[0]/sum(ranks) if ranks else 0,
                d10=stats[0],median=stats[1],p90=stats[2],maximum=stats[3],
                **{f"far_{r}":np.mean(d>=r) for r in (32,48,64)})


def measure(seed):
    draw = ocean_draw(seed)
    levels = None
    rows = []
    for mode in ["epochs","fixed","sustained"]:
        folder = ROOT/mode/f"seed-{seed}"
        if not folder.exists():
            continue
        h = json.loads((folder/"history.json").read_text())
        for t in json.loads((ROOT/"plan.json").read_text())["checkpoints"]:
            if t > h["duration"]:
                break
            with np.load(folder/f"t{t}.npz") as state:
                e = state["elevation_m"]
                if levels is None:
                    levels = dict(zero=0.,draw=calibrate(e,draw),matched=calibrate(e,.70))
                    start=e
                if t==0:
                    np.testing.assert_array_equal(start,e)
                if t in [0,12,24] and mode!="sustained":
                    name={0:"start",12:"middle",24:"end"}[t]
                    with np.load(ROOT/"baseline"/mode/f"seed-{seed}"/f"{name}.npz") as saved:
                        for k in saved.files:
                            if k in state:
                                np.testing.assert_array_equal(state[k],saved[k])
                for arm,datum in levels.items():
                    target=dict(zero=None,draw=draw,matched=.70)[arm]
                    stats=coasts(e,datum)
                    rows.append(dict(seed=seed,mode=mode,t=t,arm=arm,target=target,
                                     departure=None if target is None else stats["marine"]-target,
                                     continental=state["crust_type"].mean(),**stats))
    print(seed, levels, flush=True)
    return rows


if __name__=="__main__":
    start=perf_counter()
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=pool.map(measure,json.loads((ROOT/"plan.json").read_text())["seeds"])
        write_rows(ROOT/"coverage.csv",[row for rows in results for row in rows])
    print("Coverage seconds",perf_counter()-start)
