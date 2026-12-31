"""Fixed-bed experiment on the sensitivity of direct marine drainage."""
import json
from pathlib import Path
import sys

from matplotlib.figure import Figure
import numpy as np

from coarse_world.drainage import D8, route
from coarse_world.horizon import write_rows


def split_flow(height, level, d, power=8):
    """Hold inland transfers fixed. Route the remaining direct coastal graph.

    Use a steep slope exponent to favor concentrated channels while allowing
    small gradient changes at divides to transfer only part of a catchment.
    Positive slopes descend strictly. Flats retain the acyclic D8 directions.
    """
    sea = d["marine"]
    h = np.where(sea, level, height)
    live = (d["basin"] < 0) & ~sea
    cells = np.flatnonzero(live)
    ids = np.arange(h.size).reshape(h.shape)
    targets, weights = [], []
    for dz, dx in D8:
        j = np.roll(ids, (-dz, -dx), axis=(0, 1))[live]
        drop = h.ravel()[cells]-h.ravel()[j]
        targets.append(j)
        weights.append(np.where(d["basin"].ravel()[j] < 0,
                                np.maximum(0, drop)/np.hypot(dz, dx), 0))
    to, w = np.array(targets), np.array(weights)
    flat = w.max(axis=0) == 0
    w[:, flat] = (to[:, flat] == d["receiver"][live][flat])
    w = (w/w.max(axis=0))**power
    w /= w.sum(axis=0)

    # Subtract every direct transfer from D8 accumulation once, leaving
    # local runoff plus incoming overflows. Then accumulate the new graph.
    q = d["runoff"].ravel().copy()
    np.subtract.at(q, d["receiver"][live], d["runoff"][live])
    count = np.bincount(to[w > 0], minlength=q.size)
    idx = np.full(q.size, -1)
    idx[cells] = np.arange(len(cells))
    batch = np.flatnonzero(count[cells] == 0)
    pending = cells.size
    while batch.size:
        pending -= len(batch)
        out = to[:, batch]
        amount = w[:, batch]*q[cells[batch]]
        j = out[amount > 0]
        np.add.at(q, j, amount[amount > 0])
        np.subtract.at(count, j, 1)
        batch = np.unique(idx[j[(count[j] == 0) & (idx[j] >= 0)]])
    assert pending == 0
    flux = np.where(sea, q.reshape(sea.shape), 0)
    np.testing.assert_allclose(flux.sum(), d["runoff"][sea].sum(), atol=1e-7, rtol=0)
    return flux


def main(root):
    fig = Figure(figsize=(9, 5.3), layout="constrained")
    axes = fig.subplots(2, 4)
    rows = []
    for name in ("2026", "half", "1103"):
        folder = root/"fixed"/name
        level = json.loads((folder/"config.json").read_text())["datum"]
        event = dict(np.load(folder/"event192.npz"))
        for j, phase in enumerate(("pre", "post")):
            h = event[phase]
            d = route(h, level, event["seeds"])
            for i, q in enumerate((np.where(d["marine"], d["runoff"], 0), split_flow(h, level, d))):
                z, x = (47, 252) if name == "1103" else (275, 239)
                local = q[z-5:z+6, x-5:x+6]
                rows.append(dict(name=name, phase=phase, method=["D8", "split"][i],
                                 at=q[z,x], nearby=local.sum(), peak=local.max(),
                                 major_mouths=(q >= 200).sum(), world_peak=q.max()))
                if name != "1103":
                    ax = axes[i, j+2*(name == "half")]
                    im = ax.imshow(local, cmap="viridis", vmin=0, vmax=2600)
                    ax.scatter(5, 5, facecolors="none", edgecolors="white", s=72)
                    ax.set_xticks([])
                    ax.set_yticks([])
                    ax.set_title(f"{phase}   •   {'half' if name=='half' else 'full'}")
                    if j == 0 and name == "2026":
                        ax.set_ylabel(["D8", "Slope split"][i])
    fig.colorbar(im, ax=axes, label="Runoff at marine receivers")
    fig.suptitle("2026   /   t192   /   11 × 11 around (275, 239)")
    fig.savefig(root/"outlets.png", dpi=140)
    write_rows(root/"outlets.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
