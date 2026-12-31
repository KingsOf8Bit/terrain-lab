"""Separate survival of originally exposed rock from retreat of the dry footprint."""
import json
from pathlib import Path
import sys

import numpy as np

from coarse_world import epochs, tectonics as model
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.subduction import Subduction
from coarse_world.transport import ocean_elevation
from coarse_world.water import marine_mask
from stock_replay import ROOT, observe, tag_step


def layers(w, datum):
    h = w.thickness_m
    local = np.where(w.crust_type, .14*(h-32000), ocean_elevation(w.age_steps, .5*(h-7000)))
    supported = model._triangular_mean(local,1)
    return local>datum, supported>datum, w.elevation()>datum


def run(seed):
    plan = json.loads((ROOT/"plan.json").read_text())
    g = Grid(*plan["grid"])
    folder = ROOT/str(seed)
    ref = Path(plan["reference"])/plan["arm"]/str(seed)
    h = json.loads((ref/"history.json").read_text())
    cfg = model.Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    w,f = model.initialize(g, seed, cfg)
    datum = h["datum"]
    old_masks = layers(w, datum)
    tags = w.thickness_m*w.crust_type*(1+1j*old_masks[-1])
    rows, events = [], []
    for t in range(plan["checkpoints"][-1]+1):
        row = dict(t=t)
        if t:
            prev = w
            w, _, tr, stages = observe(g,prev,f)
            tags,stats,dst = tag_step(g,prev,w,f.velocity_xz,tr,stages,tags)
            f = epochs.reorganize(g,prev,w,f,seed,events,plan["turn_period"])
            change = w.extension[dst]>prev.extension
            grow = tr["thickening_m"][dst]>0
            surviving = tr["loss_cause"]==0
            static = surviving & ~(change | grow)
            masks = layers(w,datum)
            # Differences of binary indicators telescope, including all
            # interactions in the order own column, regional base, transient.
            for name, select in (("live",surviving), ("unchanged",static)):
                previous = 0
                for k, old, new in zip(("column","regional","transient"),old_masks,masks):
                    delta = new[dst][select].sum()-old[select].sum()
                    row[name+"_"+k] = delta-previous
                    previous = delta
            old_masks = masks
            for key in ("rejected","numeric","collision_in","collision_out","stretch"):
                row[key] = stats[key].imag
        else:
            for name in ("live","unchanged"):
                for k in ("column","regional","transient"):
                    row[name+"_"+k] = 0
            for k in ("rejected","numeric","collision_in","collision_out","stretch"):
                row[k] = 0.
        dry = old_masks[-1]
        sea = marine_mask(w.elevation(),datum)
        row.update(remaining=tags.imag.sum(),dry=tags.imag[dry].sum(),marine=tags.imag[sea].sum(),
                   enclosed=tags.imag[~(sea|dry)].sum(),previously_wet_now_dry=(tags.real-tags.imag)[dry].sum())
        if t in plan["checkpoints"]:
            with np.load(folder/f"tags{t}.npz") as saved:
                np.testing.assert_array_equal(tags.real,saved["original"])
            with np.load(ref/f"t{t}.npz") as saved:
                np.testing.assert_array_equal(w.elevation(),saved["elevation_m"])
            print(seed,t,flush=True)
        rows.append(row)
    assert events==h["events"]
    write_rows(folder/"dry-origin.csv",rows)


if __name__=="__main__":
    run(int(sys.argv[1]))
