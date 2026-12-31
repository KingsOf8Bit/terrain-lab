"""Matched, unscaled diagnostic crops. Clean maps use the project renderer."""
import numpy as np
from matplotlib.figure import Figure
from scipy.signal import find_peaks

from coarse_world.render import elevation_style
from belts_metrics import reduce4, streaks

LABELS = dict(bare="Bare rock", bare_facets="Frozen facets", control="M16",
              facets="Open facets", channels="Confined", width="Width only",
              valley="Routing + width", bare_belts="Expressed rock", belts="Belts",
              full="Full", mild="Half support", combined="Confined + belts")


def window(a, centre, size):
    z, x = centre
    idx = np.arange(size)-size//2
    return a[np.ix_((idx+z) % a.shape[0], (idx+x) % a.shape[1])]


def shade(h):
    # NW light, elevation 40 degrees. Fixed 6x vertical exaggeration.
    z, x = [(np.roll(h, -1, k)-np.roll(h, 1, k))*3/2609.0625 for k in (0, 1)]
    return (.643+.542*(z+x))/np.sqrt(1+z*z+x*x)


def panel(ax, a, **opts):
    ax.imshow(a, interpolation="nearest", **opts)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def grooves(root, seed, worlds, centre):
    arms = ("bare", "bare_facets", "control", "facets", "channels", "width", "valley", "full")
    fig = Figure(figsize=(15, 8.6), layout="constrained")
    axes = fig.subplots(4, len(arms))
    titles = ("Hillshade", "Runoff   /   log₁₀", "Net cut   /   m", "Grooves")
    for j, arm in enumerate(arms):
        d = worlds[arm]
        h = d["elevation_m"]
        net = d.get("cut_m", h*0)-d.get("sediment_m", h*0)
        mask = streaks(net, ~d["marine"])
        for i, (a, palette, lo, hi) in enumerate((
                (shade(h), "gray", .05, 1.), (np.log10(1+d["runoff"]), "viridis", 0., 3.),
                (net, "magma", 0., 450.), (mask, "gray", 0, 1))):
            ax = axes[i, j]
            panel(ax, window(a, centre, 65), cmap=palette, vmin=lo, vmax=hi)
            if not j:
                ax.set_ylabel(titles[i])
            if not i:
                ax.set_title(LABELS[arm], fontsize=10)
            if j < 2 and i >= 2:
                ax.text(.5, .5, "Frozen", ha="center", va="center", color=".8", transform=ax.transAxes)
    fig.suptitle(f"{seed}    /    t192    /    65 cells centred on z{centre[0]}, x{centre[1]}"
                 "    /    runoff 1–1000, cut 0–450 m, axial screen in white")
    fig.savefig(root/f"grooves-{seed}.png", dpi=150)


def belts(root, seed, worlds, centre, level):
    arms = ("bare", "control", "bare_belts", "belts", "full", "mild")
    fig = Figure(figsize=(16, 11.6), layout="constrained")
    axes = fig.subplots(4, len(arms))
    for j, arm in enumerate(arms):
        d = worlds[arm]
        h = d["elevation_m"]
        a = window(h, centre, 128)
        panel(axes[0, j], a, **elevation_style(level))
        axes[0, j].set_title(LABELS[arm])
        for i in (1, 2):
            ax = axes[i, j]
            panel(ax, window(shade(h), centre, 128), cmap="gray", vmin=.05, vmax=1.)
            if i == 2:
                flow = (d["runoff"]-d["loss"] >= 50) & ~d["marine"]
                lake = d["lake_depth_m"] > 0
                rgb = np.zeros((128, 128, 4))
                rgb[window(flow, centre, 128)] = [.0, .9, 1., 1.]
                rgb[window(lake, centre, 128)] = [.06, .28, .94, 1.]
                ax.imshow(rgb, interpolation="nearest")
            else:
                ax.axhline(64, lw=.7, color="gold")
                ax.axvline(64, lw=.7, color="gold")
        panel(axes[3, j], reduce4(a), **elevation_style(level))
    for ax, title in zip(axes[:, 0], ("Elevation", "Profile cuts", "Q ≥ 50 and lakes", "4×4 means")):
        ax.set_ylabel(title)
    fig.suptitle(f"{seed}    /    334 km across    /    centre z{centre[0]}, x{centre[1]}"
                 "    /    NW light, 6× vertical    /    rivers cyan, lakes blue")
    fig.savefig(root/f"belts-{seed}.png", dpi=135)


def profiles(root, seed, worlds, centre, level, tables):
    fig = Figure(figsize=(12, 7), layout="constrained")
    colours = dict(bare="#b48d69", control="#684124", bare_belts="#63a2bb",
                   belts="#22568a", full="#b12355", mild="#158646")
    along = np.arange(-64, 64)
    for ax, axis, name in zip(fig.subplots(2), (0, 1), ("N–S along", "W–E across")):
        for arm, color in colours.items():
            d = worlds[arm]
            i = tuple((value+(along if k == axis else 0)) % d["marine"].shape[k]
                      for k, value in enumerate(centre))
            y = d["elevation_m"][i]-level
            q = d["runoff"][i]-d["loss"][i]
            ax.plot(along*2.6090625, y, label=LABELS[arm], color=color,
                    ls="--" if arm.startswith("bare") else "-", lw=1.45)
            if arm == "full":
                wet = (q >= 50) & ~d["marine"][i]
                ax.scatter(along[wet]*2.6090625, y[wet], s=26, color="#00b9ce", zorder=5)
            tag = dict(seed=seed, arm=arm, axis=axis)
            for offset, h, runoff in zip(along, y, q):
                tables["profiles"].append(dict(**tag, offset=offset, elevation=h, runoff=runoff))
            # Count distinct crests along the same 4-cell-wide strip.
            a = window(d["elevation_m"], centre, 128)
            low = reduce4(np.roll(a, 2, 1-axis)).take(16, axis=1-axis)-level
            idx, info = find_peaks(low, height=1800, prominence=300)
            tables["crests"].append(dict(**tag, count=len(idx),
                                         prominence=info["prominences"].max(initial=0)))
        ax.set_title(name+" belt", loc="left")
        ax.axhline(0, color=".5", lw=.8)
        ax.grid(alpha=.18)
        ax.set_xlim(-168, 168)
        ax.set_ylim(-1500, 6100)
        ax.set_ylabel("Height above datum (m)")
    fig.axes[0].legend(ncols=6, fontsize=9)
    fig.axes[-1].set_xlabel("Distance from centre (km)")
    fig.suptitle(f"{seed}    /    profiles at z{centre[0]}, x{centre[1]}    /    cyan dots at Full runoff ≥ 50")
    fig.savefig(root/f"profiles-{seed}.png", dpi=135)


def draw(root, seed, worlds, level, crop, belt, tables):
    tables["sites"].append(dict(seed=seed, groove_z=crop[0], groove_x=crop[1],
                                belt_z=belt[0], belt_x=belt[1]))
    grooves(root, seed, worlds, crop)
    belts(root, seed, worlds, belt, level)
    profiles(root, seed, worlds, belt, level, tables)
