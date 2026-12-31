"""Close independent budgets and reproduce the capacity limit on a straight contact."""
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.tectonics import advance, controlled_rift
from stock_replay import ROOT


def room(h, uplift):
    gain = uplift/.14
    return np.maximum(0, np.minimum(65000-h, .55*(h-gain)-gain))


def strip(grid, steps=48):
    """One column of shortening per step, opening on the distant ocean side."""
    w, f = controlled_rift(grid)
    w.thickness_m[w.crust_type==1] = 38000
    f = replace(f, velocity_xz=np.array([[1,0],[0,0]]))
    records = []
    start = w.thickness_m[w.crust_type==1].sum()
    rejected = 0.
    for t in range(1,steps+1):
        w,b = advance(grid,w,f)
        mask = w.crust_type==1
        rejected += b["cap_loss_m"]
        remaining = w.thickness_m[mask].sum()
        assert b["collision"]==grid.nz and b["ocean_births"]==grid.nz
        assert not b["numerical_fills"]+b["numerical_removals"]
        np.testing.assert_allclose(remaining+rejected,start,rtol=1e-12)
        records.append(dict(t=t,incoming=b["collision_thickness_m"],
            placed=b["redistributed_thickness_m"],loss=b["cap_loss_m"],rejected=rejected,
            stock=remaining,passive_store_plus_stock=remaining+rejected,
            capacity=room(w.thickness_m,w.uplift_m)[mask].sum(),
            dry=(w.elevation()>0).sum(),continental=mask.sum(),max_m=w.thickness_m.max()))
    return records


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8")


def totals(seed, a):
    row = dict(seed=seed, first=a["t"][0], last=a["t"][-1], steps=len(a))
    for key in a.dtype.names:
        if key not in ("step","t","sum_thickness_m","continental_cells","cap_cells","relative_cap_cells"):
            row[key] = a[key].sum()
    for kind in ("thinned","thickened","both","unattributed"):
        row[kind+"_net"] = sum(row[kind+"_"+s+"_dry"]-row[kind+"_dry_"+s]
                              for s in ("isolated","sea"))
    for k in ("residual_m", "original_residual", "inland_residual"):
        row["max_abs_"+k] = np.max(abs(a[k]))
    return row


def verify_reference(ref, seed, flow, stock):
    with (ref/f"profiles-{seed}.csv").open() as stream:
        profiles = list(csv.DictReader(stream))
    with np.load(ref/f"after/{seed}/t192.npz") as w:
        w = dict(w)
        for p in profiles:
            idx = int(p["z"]),int(p["x"])
            for key in ("uplift_m","thickness_m","elevation_m","belt_m","arc_m"):
                assert float(p[key])==w[key][idx]
    for data, name in ((flow,"budget"),(stock,"stocks"),(flow,"transitions")):
        other = read(ref/f"after/{seed}/{name}.csv")
        for key in set(data.dtype.names) & set(other.dtype.names):
            np.testing.assert_array_equal(data[key],other[key])


def main():
    plan = json.loads((ROOT/"plan.json").read_text())
    ref = Path(plan["reference"])
    with (ROOT/"fixture/results.csv").open() as stream, (ref/"verified/results.csv").open() as old:
        pairs = list(zip(csv.DictReader(stream), csv.DictReader(old), strict=True))
        assert len(pairs)==45
        for a,b in pairs:
            a.pop("runtime_s")
            b.pop("runtime_s")
            assert a==b and float(a["error_m"])==0
    summaries, windows, stocks = [], [], []
    fig = Figure(figsize=(14,8),layout="constrained")
    axes = fig.subplots(2,3)
    for j,seed in enumerate(plan["seeds"]):
        folder = ROOT/str(seed)
        f, s = read(folder/"flows.csv"), read(folder/"stocks.csv")
        verify_reference(ref,seed,f,s)
        checks = plan["checkpoints"]
        for t in checks:
            a = s[t]
            with np.load(ref/f"after/{seed}/t{t}.npz") as data:
                mask = data["crust_type"]==1
                available = room(data["thickness_m"],data["uplift_m"])[mask].sum()
            stocks.append(dict(seed=seed, **{k:a[k] for k in s.dtype.names},room_m=available,
                               hard_ceiling_m=65000*mask.sum(),
                               **{k+"_retained":a[k]/s[k][0] for k in
                                  ("dry","continental","continent_m","original_m","inland_m")}))
        for start, end in [(0,192),*zip(checks,checks[1:])]:
            row = totals(seed,f[start:end])
            for stock, key in (("dry","net_dry"),("sea","net_sea"),("continent_m","continent_delta_m"),
                               ("ocean_m","ocean_delta_m")):
                assert abs(s[end][stock]-s[start][stock]-row[key])<.001
            for tag in ("original","inland"):
                assert abs(s[end][tag+"_m"]-s[start][tag+"_m"]+
                           row[tag+"_numeric"]+row[tag+"_rejected"])<.001
            summaries.append(row)
        for width in (1, 6):
            turn = (f["t"]>24) & ((f["t"]-1)%24 < width)
            windows.append(dict(width=width,**totals(seed,f[turn])))
        for key, label in (("dry","Dry area"),("continental","Continental area"),
                           ("continent_m","Labeled volume"),("original_m","Original volume"),
                           ("inland_m","Original interior volume")):
            axes[0,j].plot(s["t"],100*s[key]/s[key][0],label=label)
        axes[0,j].set_title(f"Seed {seed}")
        for key, label in (("collision_thickness_m","Offered"),("redistributed_thickness_m","Returned"),
                           ("cap_loss_m","Rejected"),("continent_repair_m","Copies"),
                           ("continent_numeric_loss_m","Numerical losses")):
            axes[1,j].plot(f["t"],np.cumsum(f[key])/1e9,label=label)
        for ax in axes[:,j]:
            ax.set_xticks([0,24,96,192])
            ax.grid(alpha=.2)
        axes[1,j].set_xlabel("Time")
    axes[0,0].set_ylabel("Share of initial stock (%)")
    axes[1,0].set_ylabel("Cumulative thickness sum (billion m)")
    for ax in axes[:,0]:
        ax.legend(fontsize=8)
    fig.suptitle("Fixed datum per seed   /   Interior tag defined at the matched initial datum   /   Repeated transfers count again")
    fig.savefig(ROOT/"stocks.png", dpi=125)
    for name, rows in (("checkpoints", stocks), ("intervals", summaries), ("turns",windows),
                       ("strip",strip(Grid(320,24)))):
        write_rows(ROOT/f"{name}.csv",rows)


if __name__=="__main__":
    main()
