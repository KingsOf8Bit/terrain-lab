"""Locate changed marine sills and follow longest uninterrupted active reaches."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure

from coarse_world.horizon import write_rows
from coarse_world.render import elevation_style
from coarse_world.water import widest_routes
from drainage_review import path_stats


def window(a, z, x, radius):
    offset = np.arange(-radius, radius+1)
    return a[(z+offset[:, None])%a.shape[0], (x+offset)%a.shape[1]]


def closures(root):
    rows = []
    fig = Figure(figsize=(11, 6.2), layout="constrained")
    axes = fig.subplots(2, 4)
    for k, (seed, step) in enumerate((("2026", 96), ("1103", 24))):
        with np.load(root/"frozen"/seed/f"t{step}.npz") as b:
            base = b["elevation_m"]-b["datum"]
            wet = b["marine"]
        for arm in (("creep", "short") if k == 0 else ("creep",)):
            d = dict(np.load(root/arm/seed/f"t{step}.npz"))
            h = base-d["cut_m"]+d["sediment_m"]
            pocket = wet & (h <= 0) & ~d["marine"]
            # Minimize the highest new bed on any former marine path.
            _, throat = widest_routes(np.where(wet, h.max()+1-h, 0), wet & d["marine"])
            z, x = np.unravel_index(throat[pocket][0], h.shape)
            assert h[z, x] > 0
            rows.append(dict(seed=seed, step=step, arm=arm, isolated=pocket.sum(), z=z, x=x,
                             old_m=base[z, x], bed_m=h[z, x], cut_m=d["cut_m"][z, x],
                             sediment_m=d["sediment_m"][z, x]))
            if arm == "short":
                continue
            for j, (a, title) in enumerate(zip((base, h, d["sediment_m"], pocket),
                                               ("Traction", "With creep", "Cover 0–500 m", "Isolated water"))):
                ax = axes[k, j]
                kw = elevation_style(0) if j < 2 else dict(cmap="magma", vmin=0, vmax=500 if j == 2 else 1)
                ax.imshow(window(a, z, x, 40), interpolation="nearest", **kw)
                ax.scatter([40], [40], s=85, facecolors="none", edgecolors="red")
                if not j:
                    ax.set_ylabel(f"{seed}  t{step}\n(z,x) = {z},{x}")
                if not k:
                    ax.set_title(title)
                ax.set_xticks([])
                ax.set_yticks([])
    write_rows(root/"sills.csv", rows)
    fig.savefig(root/"sills.png", dpi=145)


def corridors(root):
    profiles = []
    fig = Figure(figsize=(12, 7), layout="constrained")
    axes = fig.subplots(2, 3, width_ratios=(1, 1, 1.6))
    for k, seed in enumerate(("2026", "1103")):
        d = dict(np.load(root/"creep"/seed/"t192.npz"))
        level = float(np.load(root/"frozen"/seed/"t192.npz")["datum"])
        a = path_stats(d)
        i = a["head_z"]*d["marine"].shape[1]+a["head_x"]
        path = []
        for _ in range(a["longest"]):
            path.append(i)
            i = d["receiver"].flat[i]
        z, x = np.unravel_index(path, d["marine"].shape)
        cz, cx = z[len(z)//2], x[len(x)//2]
        for j, (field, title) in enumerate((("tectonic_m", "Traction"), ("elevation_m", "With creep"))):
            ax = axes[k, j]
            ax.imshow(window(d[field], cz, cx, 76), interpolation="nearest", **elevation_style(level))
            ax.set_xticks([])
            ax.set_yticks([])
            if not k:
                ax.set_title(title)
            if not j:
                ax.set_ylabel(f"{seed}   /   {len(z)} links")
            else:
                ax.plot((x-cx+256)%512-180, (z-cz+256)%512-180, color="#132d59", lw=1.2)
            axes[k, 2].plot(d[field][z, x]-level, label=title)
        axes[k, 2].legend()
        axes[k, 2].set(xlabel="Downstream link", ylabel="Height above datum (m)")
        for n, i in enumerate(path):
            profiles.append(dict(seed=seed, link=n, z=z[n], x=x[n], **{
                name: d[name].flat[i] for name in ("runoff", "loss", "cut_m", "sediment_m",
                                                    "tectonic_m", "elevation_m", "erosion_m", "deposition_m")}))
    write_rows(root/"profiles.csv", profiles)
    fig.savefig(root/"corridors.png", dpi=145)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    closures(root)
    corridors(root)
