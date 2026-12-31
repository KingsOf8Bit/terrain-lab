"""Compare the two archived motion histories. No datum feeds back into transport."""
import csv
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from scipy.spatial import cKDTree

from coarse_world import tectonics
from coarse_world.grid import Grid
from coarse_world.subduction import Subduction
from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from coarse_world.water import distance_to_land, marine_mask
from stock_replay import ROOT


def geography(w, datum, thresholds):
    e = w["elevation_m"]
    land = e > datum
    sea = marine_mask(e, datum)
    inland, offshore = distance_to_land(~land), distance_to_land(land)
    sizes = sorted(np.bincount(wrapped_labels(land).ravel())[1:], reverse=True)
    row = dict(datum=datum, dry=land.mean(), marine=sea.mean(), enclosed=(~land & ~sea).mean(),
               land32_from_marine_world=(land & (distance_to_land(sea)>=32)).mean(),
               components=len(sizes), ranks=" ".join(map(str, sizes)),
               largest=sizes[0]/land.sum(), largest_world=sizes[0]/land.size,
               dry_ocean=(land & (w["crust_type"] == 0)).mean(),
               high_gain_dry=(land & (w["uplift_m"] >= 1400)).mean())
    for name, values in (("land", inland[land]), ("sea", offshore[sea])):
        for q in (10, 50, 90, 99, 100):
            row[f"{name}_q{q}"] = np.percentile(values, q)/land.shape[1]
        for n in thresholds:
            row[f"{name}{n}"] = np.mean(values >= n)
            row[f"{name}{n}_world"] = (values >= n).sum()/land.size
    return row, land, inland, offshore


def interior(w, land, inland, start, tag):
    """Disjoint proximity classes for surviving initial deep IDs, independent of mass."""
    ids = w["crust_id"]
    alive = (ids < ids.size) & start.ravel()[ids % ids.size]
    coast = alive & land & (inland < 32)
    cells = np.argwhere(coast)
    bits = np.zeros(len(cells), int)
    wet_extension = ~land & (w["extension"] > 0)
    wet_floor = ~land & np.isin(w["birth_source"], [1, 2])
    for j, mask in enumerate((wet_extension, wet_floor, ~land & ~(wet_extension | wet_floor))):
        if mask.any():
            d, _ = cKDTree(np.argwhere(mask), boxsize=land.shape).query(cells)
            bits += (1 << j) * (d < 32)
    assert bits.all()
    result = dict(initial=start.sum(), retired=start.sum()-alive.sum(), wet=(alive & ~land).sum(),
                deep=(alive & (inland >= 32)).sum(), coastal=len(cells),
                **{f"near_{j}": (bits == j).sum() for j in range(1, 8)})
    if tag is not None:
        result.update(tag=tag.sum(), tag_dry=tag[land].sum(), tag_deep=tag[inland >= 32].sum())
    return result


def first_step(seed, layout, e, datum, start):
    """Check the very first crossing before any turn or split is eligible."""
    grid = Grid(e.shape[1],e.shape[0])
    cfg = tectonics.Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    old,f = tectonics.initialize(grid,seed,cfg,clustered=layout=="Clustered")
    np.testing.assert_array_equal(old.elevation(),e)
    w,b = tectonics.advance(grid,old,f)
    height = w.elevation()
    dry = height>datum
    d = distance_to_land(~dry)
    row = interior(vars(w), dry, d, start, None)
    assert not b["breakup_cells"]
    def far_from_sea(h):
        return ((h>datum) & (distance_to_land(marine_mask(h,datum))>=32)).sum()
    return dict(seed=seed,layout=layout,dry=dry.sum(),any_water_ge32=(d>=32).sum(),
                marine_ge32_start=far_from_sea(e),marine_ge32_end=far_from_sea(height),
                extended_wet=((w.extension>0)&~dry).sum(),**row)


def main():
    plan = json.loads((ROOT/"plan.json").read_text())
    ref = Path(plan["reference"])
    with (ref/"geography.csv").open() as stream:
        checks = {(int(r["seed"]), r["layout"], int(r["t"])): r for r in csv.DictReader(stream)}
    rows, cohorts, means, opening = [], [], [], []
    for seed in plan["seeds"]:
        dirs = [ref/k/str(seed) for k in plan["layouts"]]
        histories = [json.loads((d/"history.json").read_text()) for d in dirs]
        a, b = histories
        assert a["settings"] == b["settings"]
        divergence = next(u["step"] for u,v in zip(a["states"], b["states"])
                          if u["velocity_xz"] != v["velocity_xz"])
        fig = Figure(figsize=(15, 8), layout="constrained")
        axes = fig.subplots(2, 4)
        for i, (layout, folder) in enumerate(zip(("Hierarchy", "Clustered"), dirs)):
            for t in plan["checkpoints"]:
                with np.load(folder/f"t{t}.npz") as data:
                    w = {k:data[k] for k in ("crust_id", "crust_type", "birth_source", "elevation_m",
                                             "uplift_m", "extension", "plate_id")}
                e = w["elevation_m"]
                if not t:
                    if i:
                        np.testing.assert_array_equal(initial, w["plate_id"])
                    initial = w["plate_id"]
                    datum = np.quantile(e, .7)
                levels = {"fixed": datum}
                if t == 192:
                    levels["diagnostic"] = np.quantile(e, .7)
                for view, level in levels.items():
                    stats, land, inland, offshore = geography(w, level, plan["land_thresholds"])
                    row = dict(seed=seed, layout=layout, t=t, view=view, next_command_diff=divergence)
                    rows.append(dict(**row, **stats))
                    if view == "fixed":
                        check = checks[seed,layout,t]
                        assert check["ranks"] == stats["ranks"]
                        for key, old in (("land32","land_ge32"),("sea48","marine_ge48"),("dry","dry")):
                            np.testing.assert_allclose(stats[key], float(check[old]), atol=1e-12)
                        if not t:
                            start = inland >= 32
                            opening.append(first_step(seed,layout,e,datum,start))
                        if not i:
                            with np.load(ROOT/str(seed)/f"tags{t}.npz") as tags:
                                cohorts.append(dict(seed=seed, t=t,
                                    **interior(w, land, inland, start, tags["inland"])))
                    if t not in (0, 192):
                        continue
                    shift = np.array(e.shape) * [3, 5] // 8
                    def panel(col, field, title, style):
                        ax = axes[i,col]
                        draw_map(ax, np.roll(field, shift, axis=(0,1)), title, **style)
                        ax.axhline(shift[0]-.5, color="white", ls=":", lw=.6)
                        ax.axvline(shift[1]-.5, color="white", ls=":", lw=.6)
                    if view == "fixed":
                        panel(int(t>0), e-level, f"{layout}   {t}   ·   {land.mean():.1%} dry", elevation_style(0))
                        if t:
                            panel(2, offshore-inland, "192   ·   inland (red) / offshore", dict(
                                cmap="RdBu", vmin=-64, vmax=64))
                    else:
                        panel(3, e-level, f"192   ·   diagnostic   {level:+.0f} m", elevation_style(0))
        fig.suptitle(f"{seed}    /    Original cuts dotted    /    Fixed initial datum, ±6 km    /    Distance ±64 cells    /    Last column only reset to 30% dry")
        fig.savefig(ROOT/f"cuts-{seed}.png", dpi=125)
    for layout in ("Hierarchy", "Clustered"):
        for t, view in [(t,"fixed") for t in plan["checkpoints"]] + [(192,"diagnostic")]:
            group = [r for r in rows if (r["layout"], r["t"], r["view"]) == (layout,t,view)]
            means.append(dict(layout=layout, t=t, view=view, **{
                k:np.mean([r[k] for r in group]) for k in group[0]
                if k not in ("layout","t","view","seed","next_command_diff","ranks")}))
    for name, records in (("geography", rows), ("means", means), ("interior", cohorts), ("first-step",opening)):
        write_rows(ROOT/f"{name}.csv", records)


if __name__ == "__main__":
    main()
