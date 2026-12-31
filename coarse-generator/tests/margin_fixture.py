"""The same moving rift in both arms. Index profiles by the original shoulder."""
from dataclasses import replace
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from matplotlib.figure import Figure

from coarse_world import margins, tectonics as te
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from coarse_world.shortening import Processes

PLAN = json.loads(Path(__file__).with_name("margin_plan.json").read_text())
TIMES = (0, 2, 5, 6, 7, 8, 12, 24, 48, 72)


def section(x, h):
    """From a dry start, stop on re-emergence. Linear crossings, no extrapolation."""
    if h[0] <= 0 or not (h <= 0).any():
        return None
    k = np.flatnonzero(h <= 0)[0]
    above = np.flatnonzero(h[k:] > 0)
    end = k + above[0] if above.size else len(h)

    def cross(depth):
        hits = np.flatnonzero(h[k:end] <= -depth)
        if not hits.size:
            return np.nan
        j = k + hits[0]
        f = (h[j-1] + depth) / (h[j-1] - h[j])
        return x[j-1] + f * (x[j] - x[j-1])

    shore, edge, deep = (cross(depth) for depth in (0, 250, 2000))
    inside = (x > shore) & (x < edge)
    depth = np.trapezoid(np.r_[0, -h[inside], 250], np.r_[shore, x[inside], edge])/(edge-shore)
    return dict(shore=shore, shelf=edge-shore, mean_depth=depth, deep=deep-shore,
                slope_length=deep-edge, shelf_cells=inside.sum() if np.isfinite(edge) else np.nan)


def sequence(grid, steps, failed_steps=None, passive=True):
    w, f = te.controlled_rift(grid)
    opts = Processes(underthrust=True, distributed_rift=True)
    f = replace(f, processes=opts, passive_only=passive)
    base = te.layered(w)
    candidate = te.with_margins(w)
    yield base, candidate, {}
    for t in range(1, steps+1):
        if failed_steps is not None and t > failed_steps:
            f = replace(f, velocity_xz=np.zeros_like(f.velocity_xz))
        base, b = te.advance(grid, base, f)
        candidate, c = te.advance(grid, candidate, f)
        assert b == c
        for key in vars(base):
            np.testing.assert_array_equal(getattr(base,key),getattr(candidate,key))
        yield base, candidate, b


def run(root, passive):
    folder = root/("fixture" if passive else "first-fixture")
    folder.mkdir(parents=True)
    cfg = PLAN["fixture"]
    grid = Grid(cfg["nx"],cfg["nz"])
    z = grid.nz//4
    u = np.arange(-24, 77)
    samples, stats, events = [], [], []
    start = perf_counter()
    for name,stop in (("opening",None),("failed",cfg["failed_steps"])):
        for a,b,budget in sequence(grid,cfg["steps"],stop,passive):
            t = a.step
            anchor = int(np.flatnonzero(a.crust_id[z]==z*grid.nx)[0])
            assert anchor == (t if stop is None else min(t,stop))
            # Positive distance points west towards the active ridge.
            index = z, (anchor-u)%grid.nx
            h0,h1 = a.elevation(),b.elevation()
            instant = h0 + te._triangular_mean(margins.AMPLITUDE_M*b.margin_heat,1)
            if stop is not None:
                np.testing.assert_array_equal(h0,h1)
            events.append(dict(case=name,t=t,x=anchor,z=z,breakup=budget.get("breakup_cells",0),
                               spreading=budget.get("spreading_births",0),splits=budget.get("continental_splits",0),
                               max_instant=(instant-h0).max(),max_response=(h1-h0).max(),
                               thickness=a.thickness_m[z,anchor],strain=a.extension[z,anchor],
                               baseline=h0[z,anchor],candidate=h1[z,anchor],heat=b.rift_heat[z,anchor],
                               rupture=b.last_rupture[z,anchor]))
            if t not in TIMES:
                continue
            np.savez_compressed(folder/f"{name}-{t}.npz",**vars(b),baseline_m=h0,
                                elevation_m=h1,instant_m=instant)
            for row in range(grid.nz):
                for arm,h in (("baseline",h0),("candidate",h1)):
                    # At early times truncate at the central axis to avoid
                    # counting a crossing on the opposite margin.
                    relevant = u<=anchor
                    profile = h[row,(anchor-u[relevant])%grid.nx]
                    values = section(u[relevant],profile)
                    if values:
                        stats.append(dict(case=name,t=t,z=row,arm=arm,**values))
            for j,pos in enumerate(zip(*np.broadcast_arrays(*index))):
                samples.append(dict(case=name,t=t,z=z,x=pos[1],seaward=u[j],base=h0[pos],
                                    candidate=h1[pos],instant=instant[pos],
                                    **{key:getattr(b,key)[pos] for key in ("crust_id","plate_id","birth_source",
                                        "crust_type","age_steps","thickness_m","extension","rift_heat",
                                        "margin_heat","expressed_heat","last_rupture")}))
    write_rows(folder/"profiles.csv",samples)
    write_rows(folder/"widths.csv",stats)
    write_rows(folder/"events.csv",events)
    print("Fixture runtime",perf_counter()-start)
    show(folder,z)


def show(folder,z):
    times = (0,5,7,24,72)
    fig = Figure(figsize=(13,9),layout="constrained")
    axes = fig.subplots(len(times),2)
    x = np.arange(-96,96)
    for row,t in enumerate(times):
        with np.load(folder/f"opening-{t}.npz") as w:
            for ax,key,title in zip(axes[row],("baseline_m","elevation_m"),("Traction physics","Thermal response")):
                ax.imshow(w[key][:,x],extent=(-96.5,95.5,47.5,-.5),interpolation="nearest",**elevation_style(0))
                if not row:
                    ax.set_title(title)
                ax.plot(t,z,"o",mec="white",mfc="none",ms=5)
                if t>=7:
                    ax.axvline(t-7,ls=":",lw=1,color="white")
                if t>7:
                    ax.axvline(-.5,ls="--",lw=1,color="#ffb14a")
                ax.set_ylabel(f"t = {t}")
                ax.set_yticks([])
                if t!=72:
                    ax.set_xticks([])
                else:
                    ax.set_xlabel("Wrapped x relative to cut (cells)")
    fig.suptitle("Rifting across x = 0     ○ original parcel     dotted • first ocean floor     dashed • spreading axis")
    fig.savefig(folder/"sequence.png",dpi=140)
    fig = Figure(figsize=(14,10),layout="constrained")
    axes = fig.subplots(3,2)
    for ax,t in zip(axes.flat,(0,5,7,12,24,72)):
        with np.load(folder/f"opening-{t}.npz") as w:
            s = np.arange(-24,77)
            pos = z,t-s
            ax.plot(s,w["baseline_m"][pos],lw=2.5,c="#923f21",label="Baseline")
            ax.plot(s,w["elevation_m"][pos],lw=1.8,c="#047989",label="Candidate")
            ax.axvline(0,lw=.9,c="#303c49",label="Tracked ID")
            if t>=7:
                ax.axvline(7,ls=":",c="#734a9e",label="Breakup floor")
            if t>7:
                ax.axvline(t+.5,ls="--",c="#ca8315",label="Ridge")
            for h in (0,-250,-2000):
                ax.axhline(h,c="#707070",alpha=.4,lw=.8)
            ax.set(xlim=(-24,max(22,t+3)),ylim=(-4000,1100),title=f"Step {t}",ylabel="Elevation (m)",
                   xlabel="Cells seaward from original continental parcel")
    axes[-1,-1].legend(fontsize=8,ncol=3)
    fig.suptitle("Material-relative profile at z = 12    •    datum 0 m")
    fig.savefig(folder/"sections.png",dpi=125)


if __name__=="__main__":
    run(Path(sys.argv[1]),passive="--first" not in sys.argv[2:])
