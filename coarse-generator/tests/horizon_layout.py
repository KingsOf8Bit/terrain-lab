"""Factorial at initialization only. Fix dry area, never tune evolved water."""
import json
from time import perf_counter
import numpy as np
from matplotlib.figure import Figure

from coarse_world.grid import Grid
from coarse_world.tectonics import initialize
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from horizon_coast import ROOT, coasts


def main():
    rows=[]
    out=ROOT/"layout"
    out.mkdir(exist_ok=True)
    for seed in json.loads((ROOT/"plan.json").read_text())["seeds"]:
        fig=Figure(figsize=(12,11),layout="constrained")
        axes=fig.subplots(2,2)
        for i,name in enumerate(("Hierarchy","Wider sizes","Clustered fragments","Both")):
            w, f = initialize(Grid(),seed,clustered=i>=2,wider=bool(i%2))
            e=w.elevation()
            if i==0:
                start=w.plate_id
                v=f.velocity_xz
                with np.load(ROOT/f"epochs/seed-{seed}/t0.npz") as a:
                    np.testing.assert_array_equal(e,a["elevation_m"])
            np.testing.assert_array_equal(w.plate_id,start)
            np.testing.assert_array_equal(f.velocity_xz,v)
            datum=float(np.quantile(e,.70))
            stats=coasts(e,datum)
            rows.append(dict(seed=seed,experiment=name,continental=w.crust_type.mean(),**stats))
            title=f"{name}    /    ≥48 cells offshore {stats['far_48']:.1%}"
            im=draw_map(axes.flat[i],e-datum,title,**elevation_style(0))
        fig.colorbar(im, ax=axes,orientation="horizontal",pad=.03,label="Metres relative to initial datum",aspect=50)
        fig.suptitle(f"Seed {seed}    /    Initial land held at 30%")
        fig.savefig(out/f"{seed}.png",dpi=110)
    write_rows(ROOT/"layout.csv", rows)


if __name__=="__main__":
    start=perf_counter()
    main()
    print("Layout seconds",perf_counter()-start)
