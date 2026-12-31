"""M16 paired history checks. Use original archived outputs as controls."""
from collections import defaultdict
import json
from pathlib import Path
import sys

from matplotlib.figure import Figure
import numpy as np

from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coarse_world.water import water_metrics, widest_routes
from drainage_review import compare_routes, gates, summary, totals
from surface_checks import water_checks

ARMS = ("archive", "fixed", "area")
STEPS = (24, 96, 192)


def verify(path, old, replay):
    a, b = [json.loads((p/"history.json").read_text()) for p in (path, old)]
    for k in ("states", "events", "settings", "options", "datum", "pitch", "dt", "snapshots"):
        assert a[k] == b[k], (k, path)
    assert (path/"budget.csv").read_bytes() == (old/"budget.csv").read_bytes()
    for t in a["snapshots"]:
        with np.load(path/f"t{t}.npz") as x, np.load(old/f"t{t}.npz") as y:
            for k in y.files:
                if replay or k in ("tectonic_m", "crust_id", "plate_id", "seed_province",
                                    "uplift_m", "thickness_m", "seeds"):
                    np.testing.assert_array_equal(x[k], y[k])
            np.testing.assert_array_equal(x["elevation_m"], x["tectonic_m"]-x["cut_m"]+x["sediment_m"])
            if t in STEPS and not replay:
                with np.load(path/f"event{t}.npz") as obs:
                    for u, v in (("flow", "mean_discharge"), ("mouth", "mean_mouth"),
                                 ("before", "marine_before"), ("after", "marine")):
                        np.testing.assert_array_equal(x[v], obs[u])
    s = np.genfromtxt(path/"surface.csv", names=True, delimiter=",")
    prior = np.r_[0, s["stock"][:-1]]
    np.testing.assert_allclose(s["mobilized"], s["deposited"]+s["offshore"]+s["unresolved"], atol=1e-6, rtol=0)
    np.testing.assert_allclose(s["stock"], prior+s["deposited"]-s["recycled"]-s["retired"], atol=1e-6, rtol=0)
    obs = np.genfromtxt(path/"connectivity.csv", names=True, delimiter=",")
    if not replay:
        for k in ("isolated", "flooded"):
            np.testing.assert_array_equal(s["interval_"+k][s["sub"] == 0], obs[k])
    print(path, "matched", "all M15 arrays" if replay else "rock and sampled flow",
          "at saved times, identical motion, events and tectonic budget, sediment balanced", flush=True)
    return a, dict(**totals(path, a), max_isolated_interval=obs["isolated"].max(),
                   max_isolated_t=obs["step"][obs["isolated"].argmax()])


def read(folder, step):
    with np.load(folder/f"t{step}.npz") as a:
        d = {k: a[k] for k in ["marine", "elevation_m", "runoff", "receiver", "basin", "loss",
                                "spill_to", "overflow", "outlet", "cut_m", "sediment_m", "lake_depth_m"]}
    water_checks(d)
    with np.load(folder/f"event{step}.npz") as event:
        d["used"] = event["mouth"]
    return d


def compare_maps(root, seed, land, worlds):
    fig = Figure(figsize=(12, 8.6), layout="constrained")
    axes = fig.subplots(3, 4)
    for i, arm in enumerate(ARMS):
        d = worlds[arm]
        shift = d["marine"].astype(int) - land["marine"]
        for j, (field, title, cmap, lo, hi) in enumerate((
                (d["cut_m"], "Surviving incision  /  0–700 m", "inferno", 0, 700),
                (d["sediment_m"], "Cover  /  0–400 m", "magma", 0, 400),
                (np.log10(1+d["runoff"]), "Final flow  /  log₁₀ (1 + Q)", "viridis", 0, 3),
                (shift, "Gain blue, loss red vs traction", "RdBu", -1, 1))):
            ax = axes[i, j]
            ax.imshow(field, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest")
            if j == 3:
                ax.imshow(np.ma.masked_where(~d["marine"] | (shift != 0), d["marine"]),
                          cmap="Greys", vmin=0, vmax=4, interpolation="nearest")
            if not i:
                ax.set_title(title, fontsize=10)
            if not j:
                ax.set_ylabel(("M15", "M16", "Area trial")[i])
            ax.set_xticks([])
            ax.set_yticks([])
    fig.suptitle(f"{seed}   /   t192   /   full interval")
    fig.savefig(root/f"comparison-{seed}.png", dpi=180)


def main(root):
    tables = defaultdict(list)
    for seed in ("1103", "2026"):
        names = [seed, "half"] if seed == "2026" else [seed]
        for name in names:
            old = Path("../runs/m15")/("short" if name == "half" else "creep")/seed
            for arm in ARMS:
                path = root/arm/name
                h, row = verify(path, old, arm == "archive")
                tables["totals"].append(dict(name=name, arm=arm, **row))
                level = h["datum"]
        for t in STEPS:
            with np.load(Path("../runs/m15/frozen")/seed/f"t{t}.npz") as a:
                frozen = dict(marine=a["marine"])
            all_worlds = {}
            for name in names:
                worlds = all_worlds[name] = {a: read(root/a/name, t) for a in ARMS}
                for arm, d in worlds.items():
                    tag = dict(name=name, arm=arm, step=t)
                    tables["geometry"].append(dict(**tag, **summary(d, frozen, level)))
                    if t == 192:
                        png = root/"clean"/f"{seed}-{'half-' if name=='half' else ''}{arm}.png"
                        clean_map(d["elevation_m"], level, png)
                        assert png.read_bytes() == (root/arm/name/"t192.png").read_bytes()
                        if arm == "archive":
                            prior = "short" if name == "half" else "creep"
                            assert png.read_bytes() == (Path("../runs/m15/clean")/f"{seed}-{prior}.png").read_bytes()
                    final = np.where(d["marine"], d["runoff"], 0)
                    for kind, data in (("interval", d["used"]), ("final", final)):
                        for rank, site in enumerate(np.argsort(-data.ravel())[:10], 1):
                            z, x = divmod(site, final.shape[1])
                            tables["mouths"].append(dict(**tag, kind=kind, rank=rank, z=z, x=x,
                                                         used=d["used"][z,x], final=final[z,x]))
                    if (seed, t) in (("1103", 24), ("2026", 96)):
                        before = frozen["marine"]
                        height = d["elevation_m"]-level
                        pocket = before & (height <= 0) & ~d["marine"]
                        z, x = (300, 397) if seed == "1103" else (234, 110)
                        # Recompute limiting sill if closure migrates to a different sample.
                        if pocket.any():
                            _, throat = widest_routes(np.where(before, height.max()+1-height, 0),
                                                       before & d["marine"])
                            z, x = divmod(throat[pocket][0], height.shape[1])
                        tables["sills"].append(dict(**tag, isolated=pocket.sum(), z=z, x=x,
                            bed=height[z, x], cover=d["sediment_m"][z, x], cut=d["cut_m"][z, x]))
                for a, b in (("archive", "fixed"), ("fixed", "area")):
                    tables["pairs"].append(dict(name=name, step=t, a=a, b=b,
                                                 **compare_routes(worlds[a], worlds[b])))
            if seed == "2026":
                for arm in ARMS:
                    tables["pairs"].append(dict(name=seed, step=t, a=arm, b=arm+"-half",
                        **compare_routes(all_worlds[seed][arm], all_worlds["half"][arm])))
            if t == 192:
                compare_maps(root, seed, frozen, all_worlds[seed])
                info, radius, _ = water_metrics(~frozen["marine"])
                for name, worlds in all_worlds.items():
                    for arm, d in worlds.items():
                        for gate in gates(d, level, radius >= .8*radius.max(), info["basins"]):
                            tables["gates"].append(dict(name=name, arm=arm, **gate))
    for name, rows in tables.items():
        write_rows(root/f"{name}.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
