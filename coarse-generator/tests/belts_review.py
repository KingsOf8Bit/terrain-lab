"""Compare M17 histories to the saved M16 controls. Run from coarse-generator."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from coarse_world.drainage import batches, route
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from coarse_world.water import water_metrics
from belts_metrics import crop_centre, directions, ranges, streaks, notch
from drainage_review import compare_routes, gates, summary, totals


ARMS = ("control", "facets", "channels", "width", "valley", "belts", "combined", "full", "simple", "mild")
BELTS = {"2026": (421, 73), "1103": (396, 269)}
SILLS = {"2026": (96, 234, 110), "1103": (24, 300, 397)}


def verify(folder, source, control):
    h = json.loads((folder/"history.json").read_text())
    ref = json.loads((source/"history.json").read_text())
    for field in ("states", "events", "settings", "options", "pitch", "dt", "datum", "snapshots"):
        assert h[field] == ref[field], field
    assert (folder/"budget.csv").read_bytes() == (source/"budget.csv").read_bytes()
    for t in h["snapshots"]:
        with np.load(source/f"t{t}.npz") as old, np.load(folder/f"t{t}.npz") as new:
            if control:
                assert set(old.files) == set(new.files)
                for k in old.files:
                    np.testing.assert_array_equal(old[k], new[k], err_msg=k)
            else:
                for k in ("crust_id", "plate_id", "thickness_m", "uplift_m", "buried_m", "seeds"):
                    np.testing.assert_array_equal(new[k], old[k])
                rock = old["tectonic_m"]
                if "massif_m" in new:
                    np.testing.assert_array_equal(new["reference_m"], rock)
                    assert abs(new["massif_m"].sum()) < 1e-6
                    rock += new["massif_m"]
                    np.testing.assert_array_equal(rock > h["datum"], old["tectonic_m"] > h["datum"])
                np.testing.assert_array_equal(new["tectonic_m"], rock)
                np.testing.assert_array_equal(new["elevation_m"], rock-new["cut_m"]+new["sediment_m"])
            np.testing.assert_allclose(new["loss"].sum()+new["runoff"][new["marine"]].sum(),
                                       (~new["marine"]).sum(), rtol=0, atol=1e-6)
    if control:
        assert (source/"t192.png").read_bytes() == (folder/"t192.png").read_bytes()
    a = np.genfromtxt(folder/"surface.csv", delimiter=",", names=True)
    assert len(a) == 192 and np.all(np.abs(a["residual"]) < 1e-6)
    print(folder, "matched M16", "all arrays and PNG" if control else "rock, drive, events and budgets",
          flush=True)
    return h, dict(**totals(folder, h), t160=a["isolated"][159],
                   worst_stock_error=abs(a["stock_error"]).max(), worst_flux_error=abs(a["residual"]).max())


def deliveries(ref, d):
    """Trace one unit from every source of the ten strongest M16 mouths.

    Integrate actual split weights AND lake attenuation. Changing to sea
    removes that cell's unit of supply. The reference catchments are disjoint.
    """
    base = np.where(ref["marine"], ref["runoff"], 0)
    sites = np.argsort(-base.ravel())[:10]
    sea = d["marine"]
    nz, nx = sea.shape
    z, x = np.indices(sea.shape)
    r = d["receiver"].ravel()
    s = d.get("secondary")
    order = list(batches(r, s))
    if s is not None:
        s, w = s.ravel(), d["secondary_share"].ravel()
    keep = 1-d["loss"].ravel()/np.maximum(d["runoff"].ravel(), 1.)
    for site in sites:
        a, b = divmod(site, nx)
        radius = np.hypot((z-a+nz//2)%nz-nz//2, (x-b+nx//2)%nx-nx//2)
        sources = ~ref["marine"] & (ref["outlet"] == site)
        load = (sources & ~sea).ravel().astype(float)
        for i in order:
            flux = load[i]*keep[i]
            if s is not None:
                np.add.at(load, s[i], flux*w[i])
                flux *= 1-w[i]
            np.add.at(load, r[i], flux)
        delivery = np.where(sea, load.reshape(sea.shape), 0.)
        exact = delivery[a, b]
        local = delivery[radius <= 5].sum()-exact
        far = delivery[radius > 5].sum()
        dest = np.unravel_index(delivery.argmax(), sea.shape)
        yield dict(z=a, x=b, sources=sources.sum(), original=base[a, b], exact=exact,
                   neighbour=local, remote=far, lost=sources.sum()-exact-local-far,
                   sea_now=(sources & sea).sum(), all_near=d["runoff"][sea & (radius <= 5)].sum(),
                   used_near=d["mean_mouth"][radius <= 5].sum(),
                   peak_z=dest[0], peak_x=dest[1], peak_cells=radius[dest], peak_q=delivery[dest])


def frozen(rock, level, seeds, facets=False, channel=0):
    rock.flags.writeable = False
    d = route(rock, level, seeds, facets=facets, channel_cells=channel)
    return dict(d, elevation_m=rock)


def geometry(d, rock, high, bare):
    land = ~d["marine"]
    h = d["elevation_m"]
    net = d.get("cut_m", h*0)-d.get("sediment_m", h*0)
    marked = streaks(net, land)
    pre = streaks(-rock, land)
    now = streaks(-h, land)
    q = d["runoff"]
    window = ndimage.uniform_filter(np.where(land, 0., q), 11, mode="wrap")*121
    return dict(diagonal=streaks(net, land, True).sum(), rock_trough=pre.sum(),
                overlap=(marked & pre).sum(), visible=now.sum(), visible_net=(marked & now).sum(),
                high_grooves=(marked & high).sum(), peak_region=window.max(),
                high_lakes=(high & (d["lake_depth_m"] > 0)).sum(),
                peak_land=q[land].max(), high_river=(high & (q >= 50)).sum(),
                frozen_major_on_groove=(marked & (bare["runoff"] >= 200)).sum(),
                **ranges(h, high))


def main(root):
    tables = defaultdict(list)
    (root/"clean").mkdir(exist_ok=True)
    for deg in range(0, 181, 5):
        for split in (False, True):
            tables["planes"].append(directions(deg, split))
    for arm, split, channel, width in (("control", False, 0, False), ("facets", True, 0, False),
                                       ("channels", True, 50, False), ("width", False, 0, True),
                                       ("valley", True, 50, True)):
        for step, metrics, layers in notch(split, channel, width):
            tables["notch"].append(dict(arm=arm, step=step, **metrics))
            if step in (0, 80):
                np.savez_compressed(root/f"notch-{arm}-{step}.npz", **layers)
    for seed in BELTS:
        source = Path("../runs/m16/fixed")/seed
        for arm in ARMS:
            folder = root/arm/seed
            hist, row = verify(folder, source, arm == "control")
            level = hist["datum"]
            tables["totals"].append(dict(seed=seed, arm=arm, **row))
        for t in (24, 96, 192):
            worlds = {}
            for arm in ARMS:
                with np.load(root/arm/seed/f"t{t}.npz") as f:
                    worlds[arm] = {k: f[k] for k in (
                        "elevation_m tectonic_m cut_m sediment_m runoff mean_mouth lake_depth_m loss "
                        "secondary secondary_share receiver seeds marine basin outlet overflow".split())
                        if k in f}
            ref = worlds["control"]
            rock = ref["tectonic_m"]
            bare = frozen(rock, level, ref["seeds"])
            if t == 192:
                info, radius, _ = water_metrics(~bare["marine"])
                high = (rock > level+2000) & (ndimage.minimum_filter(
                    (rock > level).astype(int), 21, mode="wrap") > 0)
                worlds["bare"] = bare
                worlds["bare_facets"] = frozen(rock, level, ref["seeds"], True)
                worlds["bare_channels"] = frozen(rock, level, ref["seeds"], True, 50)
                worlds["bare_belts"] = frozen(worlds["belts"]["tectonic_m"], level, ref["seeds"])
            for arm, d in worlds.items():
                tag = dict(seed=seed, arm=arm, t=t)
                tables["geometry"].append(dict(**tag, **summary(d, bare, level)))
                tables["pairs"].append(dict(**tag, **compare_routes(ref, d)))
                when, z, x = SILLS[seed]
                if t == when:
                    tables["sills"].append(dict(**tag, z=z, x=x, bed=d["elevation_m"][z, x]-level,
                        cover=d["sediment_m"][z, x], pocket=tables["geometry"][-1]["pocket"]))
                if t != 192:
                    continue
                tables["detail"].append(dict(**tag, **geometry(d, rock, high, bare)))
                png = root/"clean"/f"{seed}-{arm}.png"
                clean_map(d["elevation_m"], level, png)
                if arm not in ARMS:
                    continue
                assert png.read_bytes() == (root/arm/seed/"t192.png").read_bytes()
                for row in deliveries(ref, d):
                    if arm == "control":
                        np.testing.assert_allclose(row["exact"], row["original"])
                    tables["mouths"].append(dict(**tag, **row))
                for row in gates(d, level, radius >= .8*radius.max(), info["basins"]):
                    tables["gates"].append(dict(**tag, **row))
            if t == 192:
                from belts_views import draw
                draw(root, seed, worlds, level, crop_centre(ref), BELTS[seed], tables)
        for name, rows in tables.items():
            write_rows(root/f"{name}.csv", rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
