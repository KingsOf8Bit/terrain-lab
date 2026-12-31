"""Matched maps, regional comparisons and direct parcel tracking for M18."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure

from coarse_world.drainage import connected
from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from coarse_world.water import distance_to_land
from geography_metrics import reduce_period
from geography_review import STEPS

ARMS = {"original": "Original", "blocks": "Blocks", "plates": "Weighted plates", "both": "Both"}


def bounds(mask):
    """Smallest axis-aligned wrapped box, cutting through largest empty gaps."""
    point, size = [], 0
    for values, n in zip(np.nonzero(mask), mask.shape):
        sites = np.unique(values)
        gaps = np.diff(np.r_[sites, sites[0]+n])
        span = n-gaps.max()+1
        point.append(int((sites[gaps.argmax()]-span//2+1) % n))
        size = max(size, int(span))
    return tuple(point), size


def crop(a, site, side):
    i = np.arange(side)-side//2
    z, x = site
    return a[np.ix_((z+i) % a.shape[0], (x+i) % a.shape[1])]


def panel(ax, field, **style):
    ax.imshow(field, interpolation="nearest", **style)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def load(root, seed):
    fields, masks = {}, {}
    for arm in ARMS:
        folder = root/arm/seed
        level = json.loads((folder/"config.json").read_text())["datum"]
        for t in STEPS:
            with np.load(folder/f"t{t}.npz") as d:
                a = {k: d[k] for k in ("plate_id", "crust_id", "uplift_m", "extension", "crust_type",
                                       "marine", "seeds")}
                a["h"] = d["elevation_m"]-level
            with np.load(root/"analysis"/seed/"masks"/f"{arm}-t{t}.npz") as m:
                masks[arm, t] = dict(m)
            fields[arm, t] = a
    return fields, masks


def fate(out, fields, masks):
    rows, resolution = [], []
    for arm in ARMS:
        for kind in ("chains", "tips"):
            orig = masks[arm, 0][kind+"1"]
            for t in STEPS:
                d = fields[arm, t]
                now = masks[arm, t][kind+"1"]
                ids = d["crust_id"]
                from_start = (ids < ids.size) & (orig.ravel()[ids % ids.size] > 0)
                dry = d["h"] > 0
                rows.append(dict(arm=arm, t=t, kind=kind, start=(orig > 0).sum(),
                    direct=from_start.sum(), dry=(from_start & dry).sum(),
                    marine=(from_start & d["marine"]).sum(),
                    same_class=(from_start & (now > 0)).sum(), final_class=(now > 0).sum()))
                reduced = masks[arm, t][kind+"4"]
                # Invert the phase used for block means before testing overlap.
                cover = np.roll(reduced.repeat(4, 0).repeat(4, 1), (-2, -2), (0, 1))
                for rank in range(1, now.max()+1):
                    counts = np.bincount(cover[now == rank])
                    resolution.append(dict(arm=arm, t=t, kind=kind, rank=rank, area=counts.sum(),
                        still_class=counts[1:].sum(), biggest_overlap=counts[1:].max(initial=0)))
    write_rows(out/"fate.csv", rows)
    write_rows(out/"overlap.csv", resolution)


def plate_effects(out, fields):
    """Compare identical starting continental parcels under the two partitions."""
    rows = []
    for base, trial in (("original", "plates"), ("blocks", "both")):
        start = fields[base, 0]
        land = start["crust_type"] == 1
        np.testing.assert_array_equal(land, fields[trial, 0]["crust_type"] == 1)
        reassigned = start["plate_id"] != fields[trial, 0]["plate_id"]
        for t in STEPS:
            states = []
            for arm in (base, trial):
                d = fields[arm, t]
                ids = d["crust_id"]
                live = (ids < ids.size) & land.ravel()[ids % ids.size]
                assert np.unique(ids[live]).size == live.sum()
                # Index by the initial cell, regardless of subsequent motion.
                def by_origin(mask):
                    a = np.zeros_like(land)
                    a.ravel()[ids[live & mask]] = True
                    return a
                states.append(dict(alive=by_origin(live), dry=by_origin(d["h"] > 0),
                    interior=by_origin(distance_to_land(d["h"] <= 0) >= 24.5),
                    stretched=by_origin(d["extension"] > 0), high=by_origin(d["uplift_m"] >= 1000)))
            a, b = states
            for name, cohort in (("same", land & ~reassigned), ("changed", land & reassigned)):
                common = cohort & a["alive"] & b["alive"]
                row = dict(base=base, trial=trial, t=t, initial_plate=name,
                           start=cohort.sum(), common=common.sum(),
                           lost_only_in_trial=(cohort & a["alive"] & ~b["alive"]).sum(),
                           lost_only_in_base=(cohort & ~a["alive"] & b["alive"]).sum())
                for key in ("stretched", "high", "dry", "interior"):
                    row[key+"_in_base"] = (cohort & a[key]).sum()
                    row[key+"_in_trial"] = (cohort & b[key]).sum()
                    row[key+"_changed_on_common"] = (common & (a[key] != b[key])).sum()
                rows.append(row)
    write_rows(out/"plate_effects.csv", rows)


def atlas(out, seed, fields):
    fig = Figure(figsize=(15, 10.6), layout="constrained")
    axes = fig.subplots(4, 6)
    for i, (arm, title) in enumerate(ARMS.items()):
        a = fields[arm, 0]
        ax = axes[i, 0]
        panel(ax, a["plate_id"], cmap="Set2", vmin=0, vmax=7)
        ax.contour(a["crust_type"], levels=[.5], colors="#22252a", linewidths=.6)
        ax.set_ylabel(title, fontsize=11)
        for j, t in enumerate(STEPS, 1):
            h = fields[arm, t]["h"]
            panel(axes[i, j], h, **elevation_style(0))
        panel(axes[i, -1], reduce_period(h, 4), **elevation_style(0))
    for ax, title in zip(axes[0], ("Plates and crust", "Start", "Step 24", "Step 96", "Step 192", "Final 4×4 means")):
        ax.set_title(title, fontsize=11)
    fig.suptitle(f"{seed}    /    Initial plates coloured by ID, continental crust outlined"
                 "    /    Signed terrain at one fixed datum")
    fig.savefig(out/"atlas.png", dpi=145)


def trace(out, seed, fields, masks, kind):
    # Largest final island group by membership then area, or longest projection.
    name, feature = ("region", "Island group") if kind == "chains" else ("projection", "Long projection")
    chosen = masks["both", 192][kind+"1"] == 1
    end = fields["both", 192]
    ids = end["crust_id"][chosen]
    initial = ids[ids < chosen.size]
    if not len(initial):
        raise ValueError("no surviving initial parcels for the selected feature")
    locations = [np.isin(fields["both", t]["crust_id"], initial) for t in STEPS]
    boxes = [bounds(loc) for loc in locations]
    side = min(512, max(144, ((max(size for _, size in boxes)+31)//8)*8))
    rows = []
    fig = Figure(figsize=(14, 11.8), layout="constrained")
    axes = fig.subplots(5, 5)
    for j, t in enumerate(STEPS):
        data = fields["both", t]
        living = locations[j]
        assert living.sum() == initial.size
        point = boxes[j][0]
        for i, (arm, title) in enumerate(ARMS.items()):
            a = fields[arm, t]["h"]
            panel(axes[i, j], crop(a, point, side), **elevation_style(0))
            if not j:
                axes[i, j].set_ylabel(title)
            if t == 192:
                site = tuple(((v+2)//4) for v in point)
                panel(axes[i, 4], crop(reduce_period(a, 4), site, side//4), **elevation_style(0))
        ax = axes[-1, j]
        panel(ax, crop(data["h"], point, side), cmap="gray", vmin=-5000, vmax=5000)
        z, x = np.where(crop(living, point, side))
        assert len(z) == len(initial)
        ax.scatter(x, z, s=.55, color="#ff6f35", linewidths=0)
        axes[0, j].set_title(f"Step {t}   ·   z{point[0]} x{point[1]}", fontsize=10)
        rows.append(dict(kind=kind, rank=1, step=t, centre_z=point[0], centre_x=point[1], side=side,
                         final_area=chosen.sum(), direct=initial.size, in_view=len(z),
                         dry=(data["h"][living] > 0).sum(), marine=data["marine"][living].sum(),
                         uplift_1km=(data["uplift_m"][living] >= 1000).sum(),
                         stretched=(data["extension"][living] > 0).sum(),
                         in_class=(masks["both", t][kind+"1"][living] > 0).sum(),
                         plates=" ".join(map(str, np.unique(data["plate_id"][living])))))
    axes[0, 4].set_title("Step 192   ·   4×4 means", fontsize=10)
    axes[-1, 0].set_ylabel("Both   /   parcel IDs")
    ax = axes[-1, -1]
    panel(ax, crop(end["h"], point, side), cmap="gray", vmin=-5000, vmax=5000)
    ax.contour(crop(chosen, point, side), levels=[.5], colors="#00dfff", linewidths=1.)
    ax.set_xlabel("Selected final feature")
    fig.suptitle(f"{seed}    /    {feature}    /    {side*2.6090625:.0f} km windows matched down each column"
                 "    /    orange tracks the same surviving initial parcels")
    fig.savefig(out/(name+".png"), dpi=135)
    write_rows(out/(name+".csv"), rows)


def gate_view(out, seed, fields):
    with (out/"gateways.csv").open() as file:
        gates = list(csv.DictReader(file))
    for gate in gates:
        if gate["coarse_open"] == "False":
            lost_passage(out, seed, fields, gate)
    candidates = [r for r in gates if r["arm"] == "both" and r["t"] == "192"]
    if not candidates:
        return
    gate = min(candidates, key=lambda r: float(r["width"])/float(r["diameter"]))
    point = int(gate["z"]), int(gate["x"])
    fig = Figure(figsize=(12, 6.7), layout="constrained")
    axes = fig.subplots(2, len(ARMS))
    for j, (arm, title) in enumerate(ARMS.items()):
        h = fields[arm, 192]["h"]
        panel(axes[0, j], crop(h, point, 160), **elevation_style(0))
        site = tuple((v+2)//4 for v in point)
        panel(axes[1, j], crop(reduce_period(h, 4), site, 40), **elevation_style(0))
        axes[0, j].set_title(title)
    axes[0, 0].set_ylabel("Native")
    axes[1, 0].set_ylabel("4×4 means")
    fig.suptitle(f"{seed}    /    Most restricted final basin in Both    /    z{point[0]} x{point[1]}"
                 f"    /    passage {float(gate['width']):.1f} → {float(gate['coarse_width']):.1f} native cells")
    fig.savefig(out/"gateway.png", dpi=140)


def lost_passage(out, seed, fields, gate):
    """Distinguish actual disconnection from a basin falling below a size cutoff."""
    arm, t = gate["arm"], int(gate["t"])
    centre = int(gate["z"]), int(gate["x"])
    data = fields[arm, t]
    fig = Figure(figsize=(8, 8), layout="constrained")
    axes = fig.subplots(2, 2)
    water = ListedColormap(["#ddddcf", "#12678b", "#f59939"])
    for j, scale in enumerate((1, 4)):
        h = reduce_period(data["h"], scale)
        site = tuple((v+scale//2)//scale for v in centre)
        sea = connected(h, 0., reduce_period(data["seeds"], scale) > 0)
        status = np.where(sea, 1, np.where(h <= 0, 2, 0))
        panel(axes[0, j], crop(h, site, 96//scale), **elevation_style(0))
        panel(axes[1, j], crop(status, site, 96//scale), cmap=water, vmin=0, vmax=2)
        axes[0, j].set_title("Native" if j == 0 else "4×4 means")
        axes[1, j].plot(48//scale, 48//scale, "+", color="black", ms=9)
    fig.suptitle(f"{seed}    /    {ARMS[arm]}    /    step {t}    /    z{centre[0]} x{centre[1]}\n"
                 "Blue connects to ocean     ·     Orange is enclosed     ·     Cross marks basin")
    fig.savefig(out/f"closure-{arm}-t{t}-{gate['rank']}.png", dpi=120)


def main(root, seed):
    fields, masks = load(root, seed)
    out = root/"analysis"/seed
    fate(out, fields, masks)
    plate_effects(out, fields)
    atlas(out, seed, fields)
    for kind in ("chains", "tips"):
        if masks["both", 192][kind+"1"].any():
            trace(out, seed, fields, masks, kind)
    gate_view(out, seed, fields)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
