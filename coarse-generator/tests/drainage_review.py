"""Paired audit of unchanged rock, sediment budgets and wrapped flow geometry."""
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure

from coarse_world.connectivity import wrapped_labels
from coarse_world.drainage import batches
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coarse_world.water import distance_to_land, water_metrics, widest_routes


def verify(folder, base):
    hist = json.loads((folder/"history.json").read_text())
    old = json.loads((base/"history.json").read_text())
    for field in ("states", "events", "settings", "options", "pitch", "dt", "datum"):
        assert hist[field] == old[field], field
    assert (folder/"budget.csv").read_bytes() == (base/"budget.csv").read_bytes()
    for step in hist["snapshots"]:
        with np.load(base/f"t{step}.npz") as a, np.load(folder/f"t{step}.npz") as b:
            coupled = "tectonic_m" in b
            if coupled:
                for k in set(a.files)-{"elevation_m", "depth_m"}:
                    np.testing.assert_array_equal(a[k], b[k])
                np.testing.assert_array_equal(a["elevation_m"], b["tectonic_m"])
                np.testing.assert_array_equal(b["tectonic_m"]-b["cut_m"]+b["sediment_m"],
                                              b["elevation_m"])
            else:
                np.testing.assert_array_equal(a["elevation_m"], b["elevation_m"])
            np.testing.assert_equal(b["loss"].sum()+b["runoff"][b["marine"]].sum(),
                                    (~b["marine"]).sum())
    print(folder, "matched datum, drive, events, budgets and", len(hist["snapshots"]),
          "rock checkpoints" if coupled else "frozen elevations", flush=True)
    return hist


def totals(folder, hist):
    a = np.genfromtxt(folder/"surface.csv", delimiter=",", names=True)
    keys = ("mobilized deposited offshore unresolved retired recycled lakes reaches mouths "
            "carry_s routing_s update_s flooding_s isolated exposed flooded").split()
    row = {k: a[k].sum() for k in keys}
    row["creep"] = a["creep"].sum() if "creep" in a.dtype.names else 0.
    for k in "prior retained rising same_link rise_m net_cut_m kept_pace".split():
        row[k] = a[k][a["sub"] == 0].sum()
    err = row["mobilized"]-row["recycled"]-row["retired"]-row["unresolved"]-row["offshore"]-a["stock"][-1]
    assert abs(err) < 1e-5
    return dict(**row, stock=a["stock"][-1], error=err, worst_isolation=a["isolated"].max(),
                seconds=hist["runtime_s"], tectonics_s=hist["tectonic_s"],
                snapshots_s=hist["diagnostic_routing_s"], calls=len(a))


def path_stats(d):
    sea, q, r = d["marine"], d["runoff"]-d["loss"], d["receiver"].ravel()
    active = (~sea & (d["lake_depth_m"] == 0) & (q >= 200)).ravel()
    z, x = np.indices(q.shape).reshape(2, -1)
    axial = (x == x[r]) | (z == z[r])
    length = np.zeros(q.size, int)
    straight = np.zeros_like(length)
    for i in reversed(list(batches(r))):
        j = r[i]
        length[i] = active[i]*(1+length[j])
        straight[i] = active[i]*axial[i]*(1+straight[j]*((x[i] == x[r[j]]) | (z[i] == z[r[j]])))
    cut = d.get("cut_m", np.zeros_like(q))
    net = cut - d.get("sediment_m", np.zeros_like(q))
    # Screen for straight, one-cell grooves in the surface contribution.
    grooves = np.zeros_like(sea)
    for axis in (0, 1):
        ridge = np.maximum(np.roll(net, 1, axis), np.roll(net, -1, axis))
        line = (net-ridge > 30) & ~sea
        start = np.logical_and.reduce([np.roll(line, i, 1-axis) for i in range(6)])
        for i in range(6):
            grooves |= np.roll(start, -i, 1-axis)
    at = length.argmax()
    return dict(trunk=active.sum(), longest=length.max(), head_z=z[at], head_x=x[at],
                axial=axial[active].mean(), straight=straight.max(), grooves=grooves.sum(),
                net_trunk_m=np.median(net.ravel()[active]), net_other_m=np.median(net.ravel()[~active & ~sea.ravel()]),
                cut_max=cut.max(), stock_max=d.get("sediment_m", np.zeros_like(q)).max(),
                stock_km=(d.get("sediment_m", np.zeros_like(q)) >= 1000).sum())


def largest(mask):
    return np.bincount(wrapped_labels(mask, diagonal=False).ravel())[1:].max(initial=0)


def summary(d, b, level):
    sea, q = d["marine"], d["runoff"]
    dry = d["elevation_m"] > level
    isolated = b["marine"] & ~sea & ~dry
    gained = sea & ~b["marine"]
    lost = ~sea & b["marine"]
    return dict(dry=dry.mean(), marine=sea.mean(), gained=gained.sum(), lost=lost.sum(),
                flood_patch=largest(gained), lost_patch=largest(lost), isolated=isolated.sum(),
                pocket=largest(isolated), closed=(d["loss"] > 0).sum()-(d["overflow"] > 0).sum(),
                spilling=(d["overflow"] > 0).sum(), lake_cells=(d["lake_depth_m"] > 0).sum(),
                internally_drained=(~sea.ravel()[d["outlet"]]).sum(),
                mouths=(sea & (q >= 200)).sum(), peak=q[sea].max(), **path_stats(d))


def compare_routes(a, b):
    # Test whether the same pieces of land feed the same marine regions.
    mask = ~a["marine"] & ~b["marine"]
    z, x = np.unravel_index(a["outlet"], mask.shape)
    zz, xx = np.unravel_index(b["outlet"], mask.shape)
    nz, nx = mask.shape
    dist = np.hypot((z-zz+nz//2)%nz-nz//2, (x-xx+nx//2)%nx-nx//2)
    into_a = a["marine"].ravel()[a["outlet"]]
    into_b = b["marine"].ravel()[b["outlet"]]
    major = mask & into_a & (a["runoff"].ravel()[a["outlet"]] >= 200)
    inside = mask & (a["basin"] >= 0)
    open_a = np.isin(a["basin"], a["basin"][a["overflow"] > 0])
    open_b = np.isin(b["basin"], b["basin"][b["overflow"] > 0])
    return dict(major=major.sum(), nearby=(major & into_b & (dist <= 5)).sum(),
                interior=inside.sum(), still_basin=(inside & (b["basin"] >= 0)).sum(),
                changed_spill=(inside & (b["basin"] >= 0) & (open_a != open_b)).sum(),
                changed_sink=(mask & (into_a != into_b)).sum(), changed_marine=(a["marine"] != b["marine"]).sum())


def gates(d, level, source, anchors):
    sea = d["marine"]
    distance = distance_to_land(~sea)
    width, _ = widest_routes(distance, sea & source)
    depth, _ = widest_routes(np.where(sea, level-d["elevation_m"]+1, 0.), sea & source)
    for pt in anchors:
        i = pt["z"], pt["x"]
        yield dict(**pt, width=max(0, 2*width[i]-1), depth_m=max(0, depth[i]-1), open=int(sea[i]))


def draw(root, seed, arms):
    fig = Figure(figsize=(16, 3.3*len(arms)), layout="constrained")
    axes = fig.subplots(len(arms), 5)
    base = arms["frozen"]
    titles = ("Runoff  /  log₁₀ cells", "Pools  /  open cyan, closed red",
              "Rock incision  /  0–600 m", "Sediment  /  0–400 m", "Marine gain blue, loss orange")
    for row, (arm, d) in enumerate(arms.items()):
        sea = d["marine"]
        pool = d["basin"]
        changes = sea.astype(int)-base["marine"]
        for col, (data, cmap, lo, hi) in enumerate((
                (np.log10(1+d["runoff"]), "viridis", 0, 3),
                (np.where(pool < 0, 0, 1+pool%19), "tab20", 0, 19),
                (d.get("cut_m", sea*0), "inferno", 0, 600),
                (d.get("sediment_m", sea*0), "magma", 0, 400),
                (changes, "RdBu", -1, 1))):
            ax = axes[row, col]
            ax.imshow(data, vmin=lo, vmax=hi, cmap=cmap, interpolation="nearest")
            if col == 1:
                ax.imshow(np.ma.masked_where(pool >= 0, sea.astype(float)), cmap="Greys", vmin=-.2, vmax=1.2)
                for mask, color in ((d["overflow"] > 0, "cyan"),
                                    (np.isfinite(d["spill_m"]) & (d["overflow"] == 0), "red")):
                    z, x = np.where(mask)
                    ax.scatter(x, z, s=6, c=color, edgecolors="k", lw=.3)
            if col == 4:
                ax.imshow(np.ma.masked_where(~sea | (changes != 0), sea), cmap="Greys", vmin=0, vmax=4)
            if not col:
                ax.set_ylabel(arm)
            if not row:
                ax.set_title(titles[col], fontsize=10)
            ax.set_xticks([])
            ax.set_yticks([])
    fig.suptitle(f"Seed {seed}   /   t192   /   one wrapped period")
    fig.savefig(root/f"diagnostics-{seed}.png", dpi=170)


def main(root):
    tables = {k: [] for k in ("history", "geometry", "mouths", "pairs", "gates")}
    for seed in ("2026", "1103"):
        base = Path("../runs/m13/traction")/seed
        arms = ["frozen", "coupled", "suspended", "creep"]
        if seed == "2026":
            arms.extend(["half", "fine", "short"])
        for arm in arms:
            folder = root/arm/seed
            hist = verify(folder, base)
            level = hist["datum"]
            if arm != "frozen":
                tables["history"].append(dict(seed=seed, arm=arm, **totals(folder, hist)))
        for t in (24, 96, 192):
            worlds = {}
            for arm in arms:
                folder = root/arm/seed
                with np.load(folder/f"t{t}.npz") as a:
                    worlds[arm] = {k: a[k] for k in a.files if k in {
                        "elevation_m", "marine", "basin", "loss", "runoff", "spill_m", "overflow",
                        "receiver", "outlet", "lake_depth_m", "cut_m", "sediment_m"}}
                d = worlds[arm]
                tag = dict(seed=seed, t=t, arm=arm)
                tables["geometry"].append(dict(**tag, **summary(d, worlds["frozen"], level)))
                q = np.where(d["marine"], d["runoff"], 0)
                for i in np.argsort(-q.ravel())[:15]:
                    z, x = divmod(i, q.shape[1])
                    tables["mouths"].append(dict(**tag, z=z, x=x, runoff=q[z, x]))
                if t == 192:
                    png = root/"clean"/f"{seed}-{arm}.png"
                    clean_map(d["elevation_m"], level, png)
                    assert png.read_bytes() == (folder/"t192.png").read_bytes()
            for a, b in (("frozen", "coupled"), ("frozen", "suspended"),
                         ("frozen", "creep"), ("coupled", "half"), ("suspended", "fine"), ("creep", "short")):
                if b in worlds:
                    tables["pairs"].append(dict(seed=seed, t=t, first=a, second=b,
                                                **compare_routes(worlds[a], worlds[b])))
            if t == 192:
                draw(root, seed, worlds)
                info, radius, _ = water_metrics(~worlds["frozen"]["marine"])
                source = radius >= .8*radius.max()
                for arm, world in worlds.items():
                    for point in gates(world, level, source, info["basins"]):
                        tables["gates"].append(dict(seed=seed, arm=arm, **point))
    for name, rows in tables.items():
        write_rows(root/f"{name}.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
