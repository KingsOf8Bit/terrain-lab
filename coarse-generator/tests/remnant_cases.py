"""Controlled subduction shutdown and staggered docking. No prescribed uplift."""
from dataclasses import asdict, replace
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from coarse_world import drainage, fluvial, tectonics as te
from coarse_world.arcs import arc_forcing
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.massifs import Massifs, Parameters
from coarse_world.review import account
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coarse_world.water import distance_to_land


def surface(grid, w, tau=None):
    p = replace(fluvial.Parameters.suspended(), diffusivity=54_000., facets=True,
                channel_cells=50, valley_width=True)
    m = Massifs(grid, 42, Parameters(strength=.5))
    return fluvial.History(grid, 0., w.elevation(), p, massifs=m, arc_build_time=tau)


def arc(grid, deep=False):
    w, f = te.controlled_arc(grid)
    if deep:
        # Same ocean ages, polarity and supply. 2 km thinner upper crust
        # lowers the unmodified submarine platform by 1 km at the crest.
        w.thickness_m[w.plate_id == 1] -= 2000.
    return te.layered(w), replace(f, processes=Processes(underthrust=True))


def dock():
    # As in review_cases A/C, leave 16 cells of ocean between the coasts.
    # A finite-width arrival leaves a route around the ends of the strait.
    g = Grid(256, 128)
    z, x = np.indices(g.shape)
    host = (x >= 128) & (x < 216)
    front = np.where(abs(z-64) <= 5, 112, 94)
    incoming = (x >= 40) & (x < front) & (abs(z-64) <= 52)
    land = host | incoming
    ids = z*g.nx+x
    w = te.World(0, (x >= 120).astype(np.int16), ids, np.where(land, 240, 120),
                 land.astype(np.uint8), np.where(land, 38000., 7000.),
                 np.zeros(g.shape), land.astype(np.uint8), np.full(g.shape, -1), np.zeros(g.shape))
    f = te.Forcing(np.array([[1, 1], [0, 1]]), np.full(g.shape, 7000.), ids,
                   subduction=Subduction(), arcs=arc_forcing(g, w, 2, 42),
                   processes=Processes(underthrust=True))
    return g, te.layered(w), f


def series(belt=False, tau=None, deep=False, end=None):
    if belt:
        g, w, forcing = dock()
        stop, drift = 42, [0, 1]
    else:
        g = Grid(128, 80)
        w, forcing = arc(g, deep)
        stop, drift = 24, [-1, -1]
    h = surface(g, w, tau)
    initial = w.original_m.sum()
    deleted = 0.
    for t in range(1+(end or (144 if belt else 96))):
        tr, b = {}, {}
        v = forcing.velocity_xz if t <= stop else np.tile(drift, (2, 1))
        f = replace(forcing, velocity_xz=v)
        if t:
            old = w
            w, b = te.advance(g, old, f, tr)
            deleted = account(old, w, tr, b, initial, deleted)
            h.advance(old, w, f, tr, 1)
        yield g, w, f, h, tr, b


def sites(g, f, belt):
    if belt:
        z, x = np.indices((5, 5))
        return (z+62).ravel(), (x+142).ravel()
    # Use the strongest fixed supply at the initial trench for all treatments.
    peak = int(f.arcs.supply_m.reshape(g.shape)[:, 0].argmax())
    return np.array([peak]), np.array([10])


def save_case(folder, belt=False, tau=None, deep=False):
    from coarse_world.render import clean_map
    start = perf_counter()
    folder.mkdir(parents=True)
    snapshots = (0, 12, 24, 32, 36, 42, 60, 96, 144) if belt else (0, 6, 12, 24, 25, 48, 60, 96)
    rock, records, parcels, profiles = [], [], [], []
    for g, w, f, h, tr, b in series(belt, tau, deep):
        t = w.step
        if t == 0:
            z0, x0 = sites(g, f, belt)
            ids = w.crust_id[z0, x0]
            config = dict(grid=asdict(g), seed=42, datum=0, belt=belt, arc_build_time=tau,
                          deep=deep, surface=asdict(h.p), massifs=asdict(h.massifs.p),
                          subduction=asdict(f.subduction), processes=asdict(f.processes),
                          velocities=f.velocity_xz.tolist(), last_closing_step=42 if belt else 24,
                          snapshots=snapshots, tracked=ids.tolist())
        else:
            rock.append(b)
        drift = max(0, t-24)
        pos = g.index(x0 if belt else x0-drift, z0+t if belt else z0-drift)
        np.testing.assert_array_equal(w.crust_id[pos], ids)
        seeds = drainage.ocean_seed(h.base, 0)
        sea = drainage.connected(h.height, 0., seeds)
        new = .14*tr["thickening_m"] if t else np.zeros(g.shape)
        volcano = h.volcanism
        retained = volcano.stock if volcano else np.zeros(g.shape)
        values = dict(elevation=h.height, sea_cells=distance_to_land(sea),
                      transient_belt=w.belt_m, active_gain=new, retained_gain=w.uplift_m,
                      arc_target=w.arc_m, volcanic=retained, bed=w.elevation(include_arc=False),
                      cut=h.cut, sediment=h.stock, thickness=w.thickness_m)
        for j, idx in enumerate(ids):
            parcels.append(dict(step=t, id=idx, z=pos[0][j], x=pos[1][j],
                                **{k: a[pos][j] for k, a in values.items()}))
        rec = dict(step=t, n=len(ids), dry=(h.height > 0).sum(), sea=sea.sum(),
                   collisions=b.get("collision", 0), **{k: a[pos].mean() for k, a in values.items()})
        records.append(rec)
        if t in snapshots:
            z, x = pos[0][len(ids)//2], pos[1][len(ids)//2]
            for r in range(-g.nx//2, g.nx//2):
                cell = g.index(x+r, z)
                profiles.append(dict(step=t, offset=r, id=w.crust_id[cell], z=cell[0], x=cell[1],
                                     **{k: a[cell] for k, a in values.items()}))
            marker = np.zeros(g.shape, bool)
            marker[pos] = True
            layers = {k: v for k, v in vars(w).items() if k != "step"}
            if volcano:
                layers["arc_target_m"] = layers.pop("arc_m")
            np.savez_compressed(folder/f"t{t}.npz", elevation_m=h.height, marine=sea, seeds=seeds,
                                tracked=marker, active_gain_m=new, **layers, **h.fields())
            clean_map(h.height, 0., folder/f"t{t}.png")
    for name, rows in (("cohort", records), ("parcels", parcels), ("profiles", profiles),
                       ("budget", rock), ("surface", h.rows)):
        write_rows(folder/(name+".csv"), rows)
    if volcano:
        write_rows(folder/"volcanism.csv", volcano.rows)
    config.update(final_velocities=f.velocity_xz.tolist(), runtime_s=perf_counter()-start)
    (folder/"config.json").write_text(json.dumps(config, indent=2))
    print(folder, config["runtime_s"], records[-1], flush=True)


if __name__ == "__main__":
    out = Path(sys.argv[1])/"cases"
    for name, tau, deep in (("control", None, False), ("tau4", 4., False),
                            ("tau8", 8., False), ("tau6", 6., False), ("deep", 4., True)):
        save_case(out/name, tau=tau, deep=deep)
    save_case(out/"belt", belt=True)
