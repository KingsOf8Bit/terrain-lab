"""Test the saved regional candidates against all four-connected escape paths."""
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow, breadth_first_order

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from coarse_world.water import distance_to_land, widest_routes
from stock_replay import ROOT


def cut(wet, inside, outside):
    """Unit face capacities. A cut can close around either terminal."""
    ids = np.arange(wet.size).reshape(wet.shape)
    src, dst = [], []
    for axis in (0,1):
        peer = np.roll(ids, 1, axis)
        both = wet & wet.ravel()[peer]
        src.extend([ids[both], peer[both]])
        dst.extend([peer[both], ids[both]])
    a, b = ids[inside & wet], ids[outside & wet]
    n = wet.size
    values = np.r_[np.ones(sum(map(len, src)), int), np.full(a.size+b.size, 4*n)]
    graph = csr_matrix((values, (np.concatenate([*src, np.full_like(a,n), b]),
                                 np.concatenate([*dst, a, np.full_like(b,n+1)]))), shape=(n+2,n+2))
    flow = maximum_flow(graph, n, n+1)
    residual = graph-flow.flow
    residual.eliminate_zeros()
    reachable = breadth_first_order(residual, n, return_predecessors=False)
    mask = np.zeros(n+2, bool)
    mask[reachable] = True
    return flow.flow_value, mask[:n].reshape(wet.shape)


def component(mask, point):
    labels = wrapped_labels(mask, diagonal=False)
    return (labels == labels[point]) & mask


def main():
    plan = json.loads((ROOT/"plan.json").read_text())
    rows = []
    fig = Figure(figsize=(14,10), layout="constrained")
    axes = fig.subplots(2,3)
    for j, seed in enumerate(plan["seeds"]):
        for i, arm in enumerate(plan["layouts"]):
            folder = Path(plan["reference"])/arm/str(seed)
            c = json.loads((folder/"routes.json").read_text())["candidates"][0]
            with np.load(folder/"exits.npz") as saved:
                sea, pocket, outer = (saved[k] for k in ("marine","pocket","source"))
            with np.load(folder/"t0.npz") as initial, np.load(folder/"t192.npz") as end:
                height = end["elevation_m"] - np.quantile(initial["elevation_m"], .70)
            depth = np.where(sea, -height, 0)
            centre = c["z"], c["x"]
            clear = distance_to_land(height>0)
            neck = (c["gateway_width"]+1)/2
            core = component(sea & (clear > neck), centre)
            assert not (core & outer).any()
            # Deepest point of the broad core. Compare the connected floor
            # below its best escape sill with the entire plan-view footprint.
            peak = np.unravel_index(np.argmax(depth*core), sea.shape)
            escape, _ = widest_routes(depth, outer)
            sill = escape[peak]
            floor = component(depth>sill, peak)
            row = dict(seed=seed, arm=arm, **c, pocket=pocket.sum(), core=core.sum(),
                       peak_z=peak[0], peak_x=peak[1], peak_depth=depth[peak],
                       sill=sill, floor=floor.sum(), floor_in_pocket=(floor & pocket).sum(),
                       floor_in_core=(floor & core).sum(), centre_depth=depth[centre],
                       centre_escape=escape[centre])
            for limit in (0, 2000, 4000):
                count, side = cut(sea & (depth>limit), core, outer)
                row[f"faces{limit}"] = count
                row[f"side{limit}"] = side.sum()
                if not limit:
                    region = side
            rows.append(row)
            np.savez_compressed(ROOT/f"basin-{seed}-{arm}.npz", core=core, floor=floor,
                                region=region, depth=depth, reference=outer, escape=escape)
            offset = np.array(sea.shape)//2-centre
            def roll(field):
                return np.roll(field, offset, (0,1))
            ax = axes[i,j]
            name = ("Hierarchy","Clustered")[i]
            draw_map(ax, roll(height), f"{seed}   ·   {name}   ·   {row['faces0']} faces", **elevation_style(0))
            for mask, color in ((pocket,"#ffe878"), (floor,"#ef79c0"), (region,"white"), (outer,"cyan")):
                if mask.any():
                    ax.contour(roll(mask), [.5], colors=color, linewidths=.85)
    fig.suptitle("Largest width candidates     /     yellow footprint     ·     pink below sill     ·     white minimum cut     ·     cyan open sea reference")
    fig.savefig(ROOT/"basins.png", dpi=125)
    write_rows(ROOT/"basins.csv", rows)


if __name__ == "__main__":
    main()
