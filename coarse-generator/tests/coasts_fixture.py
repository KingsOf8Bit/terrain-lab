"""Compare the true and sampled front on a straight seam and a sinuous boundary."""
from dataclasses import replace
import sys
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from coarse_world.fronts import configure
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.subduction import relief
from coarse_world.tectonics import controlled_arc


def sample(g, bend, mode):
    w, f = controlled_arc(g)
    z = np.arange(g.nz)
    phase = 2*np.pi*z/g.nz
    contact = bend*np.sin(phase)
    x = np.rint(contact).astype(int) % g.nx
    slope = bend*2*np.pi/g.nz*np.cos(phase)
    nx = 1/np.hypot(1., slope)
    nz = -nx*slope
    w.plate_id[:] = (np.arange(g.nx)-x[:, None])%g.nx < g.nx//2
    arcs = configure(g, f.arcs, 1103, mode != "raw", None, mode == "setback")
    if mode == "fit":
        arcs.retreat.fill(0)
    arcs.supply_m.fill(5600.)
    relief(g, w, replace(f, arcs=arcs), x, z, nx, nz, z*0, z*0+1, z>=0)
    assert not w.arc_m[w.plate_id == 0].any()
    assert not w.trench_m[w.plate_id == 1].any()
    # Subcell cross section peak from a quadratic fit to log amplitude.
    def peak(a):
        b = a.argmax(1)
        u, v, y = [np.log(np.maximum(a[z, (b+k)%g.nx], 1e-9)) for k in (-1,0,1)]
        return (b+g.nx//2)%g.nx-g.nx//2+.5*(u-y)/np.minimum(u-2*v+y,-1e-10)
    return dict(contact=contact, raster=(x+g.nx//2)%g.nx-g.nx//2,
                trench=peak(-w.trench_m), arc=peak(w.arc_m), trench_m=w.trench_m, arc_m=w.arc_m)


def run(out):
    out.mkdir(exist_ok=True)
    fig = Figure(figsize=(12, 6), layout="constrained")
    axes = fig.subplots(2, 4, sharey=True)
    rows = []
    for i, bend in enumerate((0., 12.)):
        for j, mode in enumerate(("raw","fit","curved","setback")):
            d = sample(Grid(160, 128), bend, mode)
            np.savez_compressed(out/f"{i}-{mode}.npz", **d)
            tr, arc = d["trench"], d["arc"]
            delta = (arc-tr)/np.hypot(1., np.gradient(d["contact"]))
            rows.append(dict(bend=bend, mode=mode, trench_sd=tr.std(),
                rms_second=np.sqrt(np.mean((np.roll(tr,1)+np.roll(tr,-1)-2*tr)**2)),
                mean_separation=delta.mean(), minimum=delta.min(), maximum=delta.max()))
            ax = axes[i,j]
            ax.plot(d["raster"], color="#737373", label="Contact")
            ax.plot(tr, color="#1678a3", label="Trench")
            ax.plot(arc, color="#bd511c", label="Arc")
            if not i:
                ax.set_title(("Raster","Local fit","First displacement","Setback")[j])
            if not j:
                ax.set_ylabel("Wrapped x offset (cells)")
            if i:
                ax.set_xlabel("Row along front")
    fig.legend(*axes[0,0].get_legend_handles_labels(), ncol=3, loc="outside lower center")
    fig.savefig(out/"fronts.png", dpi=135)
    write_rows(out/"profiles.csv", rows)


if __name__ == "__main__":
    run(Path(sys.argv[1])/"fixture")
