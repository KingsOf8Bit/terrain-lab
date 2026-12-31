"""Map and profile comparisons drawn directly from the numerical checkpoints."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from geography_metrics import reduce_period
from remnant_review import ARMS, TIMES

NAMES = {"control": "M18", "tau4": "4 steps", "tau6": "6 steps", "tau8": "8 steps",
         "deep": "4 steps · deep"}
COLORS = {"control": "#3e5066", "tau4": "#bf501e", "tau6": "#007466",
          "tau8": "#623bb3", "deep": "#719bc4"}


def panel(ax, a):
    ax.imshow(a, interpolation="nearest", **elevation_style(0))
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)


def crop(a, z, x, height, width):
    dz, dx = np.arange(height)-height//2, np.arange(width)-width//2
    return a[np.ix_((z+dz) % a.shape[0], (x+dx) % a.shape[1])]


def read(path):
    return np.genfromtxt(path, names=True, delimiter=",")


def arc_views(root):
    fig = Figure(figsize=(13, 11), layout="constrained")
    axes = fig.subplots(5, 5)
    times = (0, 24, 25, 48, 96)
    charts = Figure(figsize=(13, 7.5), layout="constrained")
    profiles, curves = charts.subplots(2, 3)
    for i, arm in enumerate(NAMES):
        folder = root/"cases"/arm
        for j, t in enumerate(times):
            with np.load(folder/f"t{t}.npz") as data:
                z, x = np.argwhere(data["tracked"])[0]
                ax = axes[i, j]
                panel(ax, crop(data["elevation_m"], z, x, 56, 64))
                ax.axhline(28, color="white", alpha=.6, lw=.7)
                ax.plot(32, 28, marker="o", ms=8, mec="#20212d", mfc="none")
                if j == 0:
                    ax.set_ylabel(NAMES[arm])
                if i == 0:
                    ax.set_title(f"{['Start','Last active','Off','Drifting','Drowned'][j]}   ·   {t}")
        rows = read(folder/"profiles.csv")
        for ax, t in zip(profiles, (24, 48, 96)):
            r = rows[(rows["step"] == t) & (abs(rows["offset"]) <= 18)]
            ax.plot(r["offset"], r["elevation"], color=COLORS[arm], lw=1.6, label=NAMES[arm])
            ax.set_title(f"Cross section   /   step {t}")
            ax.axhline(0, color="#8dbec5", lw=.6)
            ax.set_ylim(-6500, 1250)
            ax.set_xlabel("Cells from crest parcel")
        rows = read(folder/"cohort.csv")
        for ax, k, name in zip(curves, ("elevation", "volcanic", "cut"),
                               ("Surface above datum", "Volcanic rock remaining", "Cumulative bedrock removal")):
            ax.plot(rows["step"], rows[k], color=COLORS[arm], label=NAMES[arm])
            ax.set_title(name)
            ax.set_xlabel("Step")
    for ax in curves:
        ax.axvline(24, color="#253542", lw=.9, ls="--")
    curves[0].axhline(0, color="#8dbec5", lw=.7)
    for ax in charts.axes:
        ax.grid(alpha=.15)
        ax.set_ylabel("Metres")
    handles, names = profiles[0].get_legend_handles_labels()
    charts.legend(handles, names, loc="outside lower center", ncol=5)
    charts.suptitle("Ocean arc   /   Same parcel 8842   /   Closing ends after step 24", fontsize=15)
    fig.suptitle("Ocean arc   /   Windows follow the circled parcel across both joins   /   Line marks section", fontsize=15)
    fig.savefig(root/"arc.png", dpi=128)
    charts.savefig(root/"arc-profiles.png", dpi=135)


def belt_views(root):
    folder = root/"cases"/"belt"
    profiles = read(folder/"profiles.csv")
    rows = read(folder/"cohort.csv")
    fig = Figure(figsize=(15, 9), layout="constrained")
    axes = fig.subplots(3, 4, height_ratios=[1.15, 1., 1.])
    for j, (t, title) in enumerate(((0, "Start"), (32, "Collision"), (42, "Strait closed"), (144, "Quiet"))):
        with np.load(folder/f"t{t}.npz") as data:
            a = np.roll(data["elevation_m"], -t, axis=0)
            ax = axes[0, j]
            panel(ax, a[:, 32:224])
            ax.set_title(f"{title}   ·   step {t}")
            ax.axhline(64, lw=.8, color="white", alpha=.75)
            ax.contour(np.roll(data["tracked"], -t, axis=0)[:, 32:224], levels=[.5],
                       colors="#262028", linewidths=1.3)
        ax = axes[1, j]
        r = profiles[profiles["step"] == t]
        ax.plot(r["offset"], r["elevation"], lw=1.4, color="#223b55", label="Terrain")
        ax.plot(r["offset"], r["retained_gain"], color="#b14a21", label="Retained uplift")
        ax.axhline(0, lw=.6, color="gray")
        ax.axvspan(-2, 2, color="#be6a20", alpha=.18)
        ax.set(xlim=(-112, 79), ylim=(-5500, 4500), xlabel="Cells along section")
        if j == 0:
            ax.set_ylabel("Metres")
            ax.legend(fontsize=8, loc="lower center")
    for ax, key, title in zip(axes[2], ("sea_cells","active_gain","elevation","cut"),
             ("Distance to marine water", "New collision uplift", "Surface and retained uplift", "Rock removed")):
        ax.plot(rows["step"], rows[key], color="#223b55")
        if key == "elevation":
            ax.plot(rows["step"], rows["retained_gain"], color="#b14a21")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("Step")
        ax.set_ylabel({"sea_cells":"Cells", "active_gain":"Metres per step"}.get(key, "Metres"))
        ax.axvspan(17, 42, color="#be6a20", alpha=.12)
        ax.grid(alpha=.15)
    fig.suptitle("Docking   /   Host frame   /   Box tracks 25 original parcels   /   Lower curves show their means", fontsize=15)
    fig.savefig(root/"belt.png", dpi=135)


def island_sites(folder, seed, arm, d):
    h = d["height"]
    labels = wrapped_labels(h > 0)
    old = d["raised"] & d["old"] & d["ocean_island"]
    # Same phase and numerical bathymetry convention as the M18 screen.
    coarse = reduce_period(h, 4)
    with np.load(folder/arm/seed/"t192.npz") as w:
        last = w["last_arc_step"]
        ids = w["crust_id"]
    for i in np.unique(labels[old]):
        member = labels == i
        remnant = member & old
        z, x = np.unravel_index(np.where(remnant, h, -np.inf).argmax(), h.shape)
        yield dict(seed=seed, arm=arm, z=z, x=x, dry=member.sum(), remnant=remnant.sum(),
                   active=(member & (d["target"] > 0)).sum(), id=ids[z, x],
                   last_active=last[z, x], above=h[z, x], volcanic=d["volcanic"][z, x],
                   coarse_max=coarse[reduce_period(member, 4) > 0].max())


def world(root, seed):
    out = root/"analysis"
    data = {}
    ledger = []
    reduced = []
    fig = Figure(figsize=(13, 10), layout="constrained")
    axes = fig.subplots(3, 4)
    for j, arm in enumerate(ARMS):
        for i, t in enumerate(TIMES):
            with np.load(out/f"{seed}-{arm}-t{t}.npz") as f:
                d = dict(f)
            data[arm, t] = d
            ax = axes[i, j]
            panel(ax, d["height"])
            if j == 0:
                ax.set_ylabel(f"Step {t}")
            if i == 0:
                ax.set_title(NAMES[arm])
        if arm != "control":
            ledger.extend(island_sites(root, seed, arm, data[arm, 192]))
            h = reduce_period(d["height"], 4)
            v = reduce_period(d["volcanic"]*d["old"], 4)
            ridge = (v >= 1000) & (h <= 0)
            areas = np.bincount(wrapped_labels(ridge).ravel())[1:]
            reduced.append(dict(seed=seed, arm=arm, submerged=ridge.sum(),
                                largest=areas.max(initial=0), peak_m=v.max()))
    fig.suptitle(f"{seed}    /    Matched histories at a fixed datum    /    Construction time increases to the right")
    fig.savefig(out/f"{seed}-atlas.png", dpi=150)
    write_rows(out/f"{seed}-islands.csv", ledger)
    write_rows(out/f"{seed}-reduced.csv", reduced)

    # Centre the same crop in every treatment on the highest quiet crest
    # of the intermediate trial. Pair with the most obvious linear arc or
    # inherited fragment group, plus a gateway sensitive to growth.
    site = max((row for row in ledger if row["arm"] == "tau6"), key=lambda r: r["above"])
    z, x = site["z"], site["x"]
    focus = [(192, z, x, 72, "Quiet crest")]
    if seed == "1103":
        focus += [(192, 244, 332, 124, "Active chain"), (192, 19, 282, 152, "Restricted sea")]
    else:
        focus += [(192, 324, 115, 152, "Fragment group"), (24, 358, 399, 152, "Early passage")]
    fig = Figure(figsize=(13, 11.5), layout="constrained")
    axes = fig.subplots(4, 4, height_ratios=(1, 1, 1, .8))
    sections = []
    for j, arm in enumerate(ARMS):
        for i, (t, a, b, side, title) in enumerate(focus):
            ax = axes[i, j]
            panel(ax, crop(data[arm, t]["height"], a, b, side, side))
            if i == 0:
                ax.set_title(NAMES[arm])
                ax.axhline(side//2, color="white", alpha=.75, lw=.7)
                ax.axvline(side//2, color="white", alpha=.45, lw=.7)
            if j == 0:
                ax.set_ylabel(f"{title}   ·   t{t}\nz{a} x{b}   ·   {side} cells")
        d = data[arm, 192]
        ax = axes[-1, j]
        r = np.arange(-25, 26)
        ix = (x+r) % d["height"].shape[1]
        line = d["height"][z, ix]
        stock = d["volcanic"][z, ix]
        ax.fill_between(r, line-stock, line, color="#efc59a")
        ax.plot(r, line, lw=1.6, color="#18465d")
        ax.axhline(0, color="#187fa4", lw=.7)
        ax.axvline(0, color="#555555", ls=":", lw=.8)
        ax.set(xlim=(-25, 25), ylim=(-6500, 2000), xlabel="Cells from quiet crest")
        if j == 0:
            ax.set_ylabel("Metres above datum")
        for k, offset in enumerate(r):
            sections.append(dict(arm=arm, z=z, x=ix[k], offset=offset, elevation=line[k],
                                 support=stock[k], target=d["target"][z, ix[k]]))
    fig.suptitle(f"{seed}    /    Same windows across columns    /    Bottom section through top row"
                 "    /    Orange shows active support in M18 and surviving rock in trials")
    fig.savefig(out/f"{seed}-regions.png", dpi=139)
    write_rows(out/f"{seed}-sections.csv", sections)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    arc_views(root)
    belt_views(root)
    for seed in ("1103", "2026"):
        world(root, seed)
