"""Change cadence for one interval with the starting bed held fixed."""
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.figure import Figure

from coarse_world.fluvial import Parameters, evolve
from coarse_world.drainage import connected, route
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from drainage_regions import window


def single(folder, t, n):
    c = json.loads((folder/"config.json").read_text())
    p = Parameters(**c["surface_model"])
    level = c["datum"]
    with np.load(folder/f"event{t}.npz") as data:
        h, seeds, rock, start = (data[k] for k in ("pre", "seeds", "province", "before"))
    initial = h
    g = Grid(*h.shape[::-1])
    q = np.zeros_like(h)
    for _ in range(n):
        d = route(h, level, seeds, p.loss)
        e, s, _ = evolve(g, h, level, d, rock, 1/n, p)
        q += np.where(d["marine"], d["runoff"], 0)/n
        h = h-e+s
    end = route(h, level, seeds, p.loss)
    pocket = start & ~end["marine"] & (h <= level)
    at = (191, 110) if t == 160 else (275, 239)
    return dict(step=t, start=folder.name, passes=n, isolated=pocket.sum(),
                before_m=initial[at]-level, after_m=h[at]-level, used=q[at],
                final=end["runoff"][at] if end["marine"][at] else 0.,
                total_mouth=q.sum())


def main(root):
    rows = []
    for t in (160, 192):
        for name in ("2026", "half"):
            for n in (1, 2, 4, 8):
                rows.append(single(root/"fixed"/name, t, n))
    write_rows(root/"interval.csv", rows)
    fig = Figure(figsize=(10, 6.8), layout="constrained")
    axes = fig.subplots(2, 3)
    for i, name in enumerate(("2026", "half")):
        folder = root/"fixed"/name
        level = json.loads((folder/"config.json").read_text())["datum"]
        with np.load(folder/"event160.npz") as a:
            for j, (key, label) in enumerate(zip(("pre", "post", "pocket"),
                                                  ("Before surface pass", "After full interval", "Lost marine access"))):
                ax = axes[i, j]
                data = window(a[key], 191, 110, 31)
                if j == 2:
                    ax.imshow(data, cmap="magma", vmin=0, vmax=1)
                else:
                    ax.imshow(data-level, cmap="terrain", vmin=-200, vmax=600)
                    ax.contour(data-level, levels=[0], colors="#17203f", linewidths=.6)
                ax.scatter([31], [31], s=100, facecolors="none", edgecolors="red")
                ax.set_xticks([])
                ax.set_yticks([])
                if not i:
                    ax.set_title(label)
                if not j:
                    ax.set_ylabel(["One step", "Two half steps"][i])
    fig.suptitle("2026  /  t160   •   same datum, different prior sediment histories")
    fig.savefig(root/"interval.png", dpi=135)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
