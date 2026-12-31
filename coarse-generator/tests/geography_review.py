"""Audit one crossed initialization experiment at both scales, from saved arrays."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coarse_world.water import distance_to_land
from geography_metrics import measure

STEPS = (0, 24, 96, 192)


def audit(folder, ref, tag, tables):
    h = json.loads((folder/"history.json").read_text())
    for k in ("datum", "settings", "options", "massif_model", "surface_model",
              "snapshots", "pitch", "dt", "turn", "lake_loss"):
        assert h[k] == ref[k], k
    for k, v in h["args"].items():
        if k not in ("out", "blocks", "weighted_plates"):
            assert ref["args"][k] == v, k
    states = h["states"]
    assert len(states) == 193 and states[0]["drive"] == ref["states"][0]["drive"]
    for key in ("drive", "velocity_xz", "contacts", "areas"):
        changed = [s["step"] for s, r in zip(states, ref["states"]) if s[key] != r[key]]
        tables["divergence"].append(dict(**tag, field=key, first=min(changed, default=None),
                                         changed_states=len(changed)))
    splits = [e for e in h["events"] if e["kind"] == "split"]
    fields = np.genfromtxt(folder/"budget.csv", names=True, delimiter=",")
    surface = np.genfromtxt(folder/"surface.csv", names=True, delimiter=",")
    assert len(surface) == len(fields) == 192
    error = sum(surface[k].sum()*sign for k, sign in (
        ("mobilized", 1), ("recycled", -1), ("retired", -1), ("offshore", -1),
        ("unresolved", -1))) - surface["stock"][-1]
    assert abs(error) < 1e-5
    tables["histories"].append(dict(**tag, datum=h["datum"], seconds=h["runtime_s"],
        tectonics=h["tectonic_s"], routing=surface["routing_s"].sum(), update=surface["update_s"].sum(),
        stock_error=error, rock_error=abs(fields["combined_residual"]).max(),
        splits=" ".join(str(e["step"]) for e in splits), gained=sum(len(s["gained"]) for s in states),
        pairs=len(states[0]["contacts"]), collision=fields["collision"].sum(),
        breakup=fields["breakup_cells"].sum(), subducted=fields["subducted"].sum(),
        numerical=fields["numerical_removals"].sum()))
    return h


def carriers(d, start, level):
    """Direct survivors only. Crust recycled into a different ID is not a survivor."""
    ids = d["crust_id"]
    parent = ids % ids.size
    initial = (ids < ids.size) & (start["crust_type"].ravel()[parent] == 1)
    exposed = start["elevation_m"].ravel()[parent] > level
    if "block_id" in start:
        labels = start["block_id"].ravel()[parent]
        kinds = dict(shield=initial & (labels > 0), belt=initial & (labels < 0) & (labels >= -5),
                     fragment=initial & (labels < -5))
    else:
        kinds = dict(assembly=initial)
    return initial, exposed, kinds


def feature_stats(d, start, level, mask):
    ids = d["crust_id"]
    initial, exposed, kinds = carriers(d, start, level)
    origins = ids[initial & mask]
    info = dict(direct=len(origins), once_dry=(initial & mask & exposed).sum(),
                new_stretched=(mask & (d["birth_source"] == 4)).sum(),
                oceanic=(mask & (d["crust_type"] == 0)).sum(),
                thickened=(mask & (d["uplift_m"] >= 1000)).sum(),
                extended=(mask & (d["extension"] > 0)).sum(),
                deposit_m=d["sediment_m"][mask].mean(), dominant_block=None,
                shield=None, belt=None, fragment=None)
    if "block_id" in start and len(origins):
        key, count = np.unique(start["block_id"].ravel()[origins], return_counts=True)
        info.update({k: (v & mask).sum() for k, v in kinds.items()})
        info["dominant_block"] = key[count.argmax()]
    return info


def geography(folder, out, h, tag, t, start, tables):
    level = h["datum"]
    with np.load(folder/f"t{t}.npz") as f:
        d = {k: f[k] for k in ("crust_id", "crust_type", "extension", "uplift_m",
              "elevation_m", "sediment_m", "marine", "seeds", "birth_source")}
    height = d["elevation_m"]-level
    if t == 0:
        for p, area in enumerate(h["states"][0]["areas"]):
            mask = start["plate_id"] == p
            radius = distance_to_land(~mask)[mask].max()
            pieces = wrapped_labels(mask, diagonal=False).max()
            assert mask.sum() == area
            if h["args"]["weighted_plates"]:
                assert pieces == 1 and area > .04*mask.size and radius > 20
            tables["plates"].append(dict(**tag, id=p, area=area, components=pieces, radius=radius,
                neighbours=sum(p in pair for pair in h["states"][0]["contacts"])))
    _, exposed, kinds = carriers(d, start, level)
    for kind, mask in kinds.items():
        tables["survival"].append(dict(**tag, t=t, kind=kind, living=mask.sum(),
            dry_now=(mask & (height > 0)).sum(), dry_then=(mask & exposed).sum(),
            both=(mask & exposed & (height > 0)).sum(), shallow=(mask & d["marine"] & (height >= -200)).sum()))
    features = {}
    masks = {}
    for scale in (1, 4):
        key = dict(**tag, t=t, scale=scale)
        row, regions, (a, sea, width, depth) = measure(height, d["seeds"], scale)
        tables["geometry"].append(dict(**key, **row))
        name = f'{tag["arm"]}-t{t}'
        if scale == 1:
            np.testing.assert_array_equal(d["marine"], sea)
            png = out/"clean"/(name+".png")
            clean_map(d["elevation_m"], level, png)
            if t == 192:
                assert png.read_bytes() == (folder/"t192.png").read_bytes()
            features = regions
        else:
            clean_map(a, 0., out/"means"/(name+".png"))
            for index, (basin, _) in enumerate(features["basins"]):
                site = tuple((basin[k]+scale//2)//scale % n for k, n in zip(("z","x"), a.shape))
                tables["gateways"].append(dict(**tag, t=t, rank=index+1, **basin,
                    coarse_open=sea[site], coarse_bed=a[site], coarse_width=width[site],
                    coarse_depth=depth[site]))
        for kind, results in regions.items():
            field = np.zeros(a.shape, np.int32)
            for rank, (info, mask) in enumerate(results, 1):
                field[mask] = rank
                source = feature_stats(d, start, level, mask) if scale == 1 else {}
                tables[kind].append(dict(**key, rank=rank, **info, **source))
            masks[f"{kind}{scale}"] = field
    (out/"masks").mkdir(exist_ok=True)
    np.savez_compressed(out/"masks"/(name+".npz"), **masks)


def read_start(folder):
    with np.load(folder/"t0.npz") as data:
        return {k: data[k] for k in ("plate_id", "crust_type", "age_steps", "thickness_m", "elevation_m",
                 "block_id", "seed_province", "deformation_age") if k in data}


def main(root, seed, arms):
    out = root/"analysis"/seed
    out.mkdir(parents=True, exist_ok=True)
    tables = defaultdict(list)
    ref = json.loads((root/"original"/seed/"history.json").read_text())
    starts = {arm: read_start(root/arm/seed) for arm in arms}
    base = starts["original"]
    for arm, start in starts.items():
        folder = root/arm/seed
        tag = dict(seed=seed, arm=arm)
        h = audit(folder, ref, tag, tables)
        assert start["crust_type"].sum() == base["crust_type"].sum()
        if not h["args"]["weighted_plates"]:
            np.testing.assert_array_equal(start["plate_id"], base["plate_id"])
        elif "plates" in starts:
            np.testing.assert_array_equal(start["plate_id"], starts["plates"]["plate_id"])
        source = "blocks" if h["args"]["blocks"] else "original"
        if source in starts:
            for k in ("thickness_m", "crust_type", "deformation_age", "seed_province"):
                np.testing.assert_array_equal(start[k], starts[source][k])
        for t in STEPS:
            geography(folder, out, h, tag, t, start, tables)
        print(seed, arm, "verified", STEPS, flush=True)
    for table, rows in tables.items():
        rows.sort(key=lambda row: row.get("scale", 1))
        write_rows(out/(table+".csv"), rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2], sys.argv[3:])
