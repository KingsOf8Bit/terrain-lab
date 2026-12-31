"""Compare the two build times with the same M18 carriers and ocean gates."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage
from scipy.spatial import distance

from coarse_world.connectivity import wrapped_labels
from coarse_world.drainage import batches, connected
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coarse_world.water import distance_to_land
from belts_metrics import streaks
from drainage_review import compare_routes, totals
from geography_metrics import gateways, islands

ARMS = ("control", "tau4", "tau6", "tau8")
TIMES = (24, 96, 192)


def check_history(folder, control, arm):
    hist = json.loads((folder/"history.json").read_text())
    for key in ("settings", "options", "surface_model", "massif_model", "states", "events",
                "pitch", "dt", "datum", "turn", "snapshots", "lake_loss"):
        assert hist[key] == control[key], key
    for k, v in hist["args"].items():
        if k not in ("out", "arc_build_time"):
            assert v == control["args"][k], k
    assert hist["args"].get("arc_build_time") == (None if arm == "control" else float(arm[3:]))
    rock = np.genfromtxt(folder/"budget.csv", delimiter=",", names=True)
    flux = np.genfromtxt(folder/"surface.csv", delimiter=",", names=True)
    assert len(rock) == len(flux) == 192
    assert abs(rock["combined_residual"]).max() < .001
    row = dict(**totals(folder, hist), slab=rock["ocean_ocean_thickness_m"].sum(),
               rock_error=abs(rock["combined_residual"]).max(), sediment_error=abs(flux["residual"]).max())
    return row


def budget(folder):
    v = np.genfromtxt(folder/"volcanism.csv", delimiter=",", names=True)
    s = np.genfromtxt(folder/"surface.csv", delimiter=",", names=True)
    np.testing.assert_array_equal(v["step"], np.arange(1, len(v)+1))
    np.testing.assert_array_equal(v["previous"][1:], v["remaining"][:-1])
    np.testing.assert_allclose(v["retired"], v["subducted"]+v["unsupported"]+v["numerical"]+v["collision"])
    assert (v["eroded"] <= s["mobilized"]-s["recycled"]+1e-6).all()
    assert abs(v["error"]).max() < 1e-6 and v["peak"].max() <= 5600.
    error = (v["built"]-v["retired"]-v["eroded"]).sum()-v["remaining"][-1]
    assert abs(error) < 1e-5
    row = {k: v[k].sum() for k in ("built", "retired", "eroded", "subducted", "unsupported", "numerical")}
    return dict(**row, remaining=v["remaining"][-1], error=error, worst=abs(v["error"]).max(),
                peak=v["peak"].max()), v


def load(folder, t, level, ref=None, ledger=None):
    with np.load(folder/f"t{t}.npz") as data:
        d = dict(data)
    h = d["elevation_m"]
    np.testing.assert_array_equal(h, d["tectonic_m"]-d["cut_m"]+d["sediment_m"])
    np.testing.assert_array_equal(connected(h, level, d["seeds"]), d["marine"])
    np.testing.assert_allclose(d["loss"].sum()+d["runoff"][d["marine"]].sum(),
                               (~d["marine"]).sum(), rtol=0, atol=1e-6)
    if ref is not None:
        for key in ("crust_id", "crust_type", "plate_id", "age_steps", "thickness_m", "uplift_m",
                    "buried_m", "trench_m", "belt_m", "massif_m", "thickening_m", "boundary_type"):
            if key in ref:
                np.testing.assert_array_equal(d[key], ref[key], err_msg=key)
        np.testing.assert_array_equal(d["arc_target_m"], ref["arc_m"])
        np.testing.assert_allclose(d["reference_m"]+ref["arc_m"], ref["reference_m"], atol=1e-8, rtol=0)
        gross = d["volcanic_gross_m"]
        np.testing.assert_array_equal(d["reference_m"]+d["massif_m"]+gross, d["tectonic_m"])
        np.testing.assert_array_equal(gross-d["volcanic_cut_m"], d["volcanic_m"])
        assert (d["volcanic_cut_m"] <= d["cut_m"]+1e-8).all()
        assert not gross[d["crust_type"] == 1].any()
        assert (d["volcanic_added_m"][ref["arc_m"] == 0] == 0).all()
        assert gross.max() <= 5600. and d["volcanic_m"].min() >= -1e-8
        if t:
            np.testing.assert_allclose(d["volcanic_m"].sum(), ledger["remaining"][t-1])
            np.testing.assert_allclose(d["volcanic_added_m"].sum(), ledger["built"][t-1])
        else:
            np.testing.assert_array_equal(h, ref["elevation_m"])
    return d


def identify(d, level, t):
    """Direct relief attribution holds incision and sediment fixed."""
    h = d["elevation_m"]-level
    v = d["volcanic_m"] if "volcanic_m" in d else d["arc_m"]
    old = (v >= 1000) & (t-d["last_arc_step"] >= 12) if "last_arc_step" in d else np.zeros_like(h, bool)
    raised = (h > 0) & (h <= v)
    return v, old, raised


def extent(mask):
    # Wrapped maximum separation within one eight-connected patch.
    groups = wrapped_labels(mask)
    sizes, spans = [], []
    for i in range(1, groups.max()+1):
        z, x = np.where(groups == i)
        sizes.append(len(z))
        a, b = (distance.pdist(axis[:, None]) for axis in (z, x))
        spans.append(np.hypot(np.minimum(a, mask.shape[0]-a), np.minimum(b, mask.shape[1]-b)).max(initial=0))
    return len(sizes), max(sizes, default=0), max(spans, default=0.)


def shares(d, destinations):
    """Fraction of each cell's unit runoff reaching any selected outlet."""
    r, alt, weight, q, loss = (d[k].ravel() for k in
        ("receiver", "secondary", "secondary_share", "runoff", "loss"))
    a = (destinations & d["marine"]).ravel().astype(float)
    keep = 1-loss/np.maximum(q, 1.)
    for i in reversed(list(batches(r, alt))):
        a[i] = keep[i]*((1-weight[i])*a[r[i]]+weight[i]*a[alt[i]])
    a[d["marine"].ravel()] = 0.
    np.testing.assert_allclose(a.sum(), d["runoff"][destinations & d["marine"]].sum(), atol=1e-6)
    return a


def audit_map(tables, out, tag, level, ref, d, source, high, chain):
    h = d["elevation_m"]-level
    sea = d["marine"]
    v, old, raised = identify(d, level, tag["step"])
    land = wrapped_labels(h > 0)
    ocean_island = (land > 0) & ~np.isin(land, np.unique(land[d["crust_type"] == 1]))
    groups = islands(h > 0, sea, 1)[0]
    count, largest, span = extent(raised)
    quiet = old & raised
    active = raised & (ref["arc_m"] > 0)
    net = d["cut_m"]-d["sediment_m"]
    lakes = d["lake_depth_m"] > 0
    grooves = streaks(net, ~sea)
    np.testing.assert_array_equal(connected(h, 0., ref["seeds"]), sea)
    tables["maps"].append(dict(**tag, dry=(h > 0).sum(), sea=sea.sum(),
        source_changed=(d["seeds"] != ref["seeds"]).any(), raised=raised.sum(),
        on_active=active.sum(), remnant=quiet.sum(), old_submerged=(old & sea).sum(),
        old_islands=np.unique(land[quiet & ocean_island]).size,
        all_islands=np.unique(land[raised & ocean_island]).size,
        patches=count, largest=largest, span=span, peak=v.max(), grouped=groups["grouped"],
        original_group_cells=chain.sum(), group_still_dry=(chain & (h > 0)).sum(),
        high_lakes=(high & lakes).sum(), high_changed=(high & (lakes != (ref["lake_depth_m"] > 0))).sum(),
        grooves=grooves.sum(), groove_continental=(grooves & (d["crust_type"] == 1)).sum(),
        visible_grooves=(grooves & streaks(-h, ~sea)).sum(), diagonal=streaks(net, ~sea, True).sum(),
        **compare_routes(ref, d)))
    pockets, width, depth = gateways(h, sea, 1)
    for i, (p, _) in enumerate(source, 1):
        site = p["z"], p["x"]
        tables["gates"].append(dict(**tag, rank=i, **p, open=sea[site], bed=h[site],
            new_width=width[site], new_depth=depth[site], pocket_count=len(pockets)))
    q0 = np.where(ref["marine"], ref["runoff"], 0)
    q = np.where(sea, d["runoff"], 0)
    z, x = np.indices(sea.shape)
    for i, idx in enumerate(np.argsort(-q0.ravel())[:10], 1):
        a, b = divmod(idx, sea.shape[1])
        nz, nx = sea.shape
        dist = np.hypot((z-a+nz//2)%nz-nz//2, (x-b+nx//2)%nx-nx//2)
        local = dist <= 5
        pz, px = np.unravel_index(np.where(local, q, 0).argmax(), q.shape)
        common = None
        if q[a, b] < .8*q0[a, b]:
            # Minimum delivered share per source bounds actual overlap
            # without assuming that the strongest nearby mouth is the same river.
            common = np.minimum(shares(ref, dist == 0), shares(d, local)).sum()
        tables["mouths"].append(dict(**tag, rank=i, z=a, x=b, original=q0[a, b], updated=q[a, b],
            local_before=q0[local].sum(), local_after=q[local].sum(), peak_z=pz, peak_x=px,
            peak=q[pz, px], displacement=dist[pz, px], matched_local=common))
    name = f"{tag['seed']}-{tag['arm']}-t{tag['step']}"
    clean_map(d["elevation_m"], level, out/"clean"/(name+".png"))
    np.savez_compressed(out/(name+".npz"), old=old, raised=raised, volcanic=v,
                        marine=sea, ocean_island=ocean_island, height=h, target=ref["arc_m"])


def inland(tables, seed, start, end, level):
    # Earlier collision sites, regardless of their later survival or exposure.
    near = distance_to_land(start["marine"])
    early = (start["uplift_m"] >= 1000) & (near <= 20) & (start["elevation_m"] > level)
    i = start["crust_id"][early]
    common, left, right = np.intersect1d(i, end["crust_id"], return_indices=True)
    z = np.flatnonzero(early)[left]
    far = distance_to_land(end["marine"]).ravel()[right]
    late = (far >= 35) & (end["belt_m"].ravel()[right] == 0) & (
        .14*end["thickening_m"].ravel()[right] < 1)
    row = dict(seed=seed, initial=i.size, surviving=common.size, inland=late.sum())
    stable = late & (abs(end["uplift_m"].ravel()[right]-start["uplift_m"].ravel()[z]) < 100)
    for kind, mask in (("quiet_at_end", late), ("gain_change_under_100m", stable)):
        record = dict(**row, kind=kind, count=mask.sum())
        for name in ("uplift_m", "cut_m", "elevation_m", "sediment_m"):
            change = end[name].ravel()[right]-start[name].ravel()[z]
            record[name+"_delta"] = np.median(change[mask]) if mask.any() else None
        tables["inland"].append(record)


def main(root):
    out = root/"analysis"
    out.mkdir(exist_ok=True)
    tables = defaultdict(list)
    for name in ("tau4", "tau6", "tau8", "deep"):
        tables["volcanism"].append(dict(seed="fixture", arm=name, **budget(root/"cases"/name)[0]))
    for seed in ("1103", "2026"):
        base = root/"control"/seed
        ref = json.loads((base/"history.json").read_text())
        level = ref["datum"]
        ledgers = {}
        for arm in ARMS:
            folder = root/arm/seed
            tag = dict(seed=seed, arm=arm)
            row = check_history(folder, ref, arm)
            assert (folder/"budget.csv").read_bytes() == (base/"budget.csv").read_bytes()
            tables["histories"].append(dict(**tag, **row))
            if arm != "control":
                stats, ledgers[arm] = budget(folder)
                tables["volcanism"].append(dict(**tag, **stats))
        for t in ref["snapshots"]:
            d = load(base, t, level)
            if t in TIMES:
                h = d["elevation_m"]-level
                source = gateways(h, d["marine"], 1)[0]
                groups = islands(h > 0, d["marine"], 1)[1]
                chain = np.zeros_like(h, bool)
                for _, mask in groups:
                    chain |= mask
                rock = d["tectonic_m"]-level
                high = (rock > 2000) & (ndimage.minimum_filter((rock > 0).astype(int), 21, mode="wrap") > 0)
                if t == 96:
                    previous = d
                if t == 192:
                    inland(tables, seed, previous, d, level)
            for arm in ARMS:
                trial = d if arm == "control" else load(root/arm/seed, t, level, d, ledgers[arm])
                if t in TIMES:
                    audit_map(tables, out, dict(seed=seed, arm=arm, step=t), level, d, trial,
                              source, high, chain)
                    if t == 192:
                        png = out/"clean"/f"{seed}-{arm}-t192.png"
                        assert png.read_bytes() == (root/arm/seed/"t192.png").read_bytes()
            print(seed, t, "matched rocks and motion, checked budgets", flush=True)
    for name, rows in tables.items():
        write_rows(out/(name+".csv"), rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
