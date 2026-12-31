"""Read the complete declared set. No selection or feedback into generation."""
import csv
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle
from scipy import ndimage

from coarse_world.epochs import paths
from coarse_world.render import draw_map, elevation_style
from coarse_world.water import water_metrics

ROOT = Path("../runs/m8")
SEEDS = [int(s) for s in (ROOT/"seeds.txt").read_text().split()]


def write_csv(name, rows):
    with (ROOT/name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def lifetimes(history):
    states = history["states"]
    parents = {e["daughter"]: e["parent"] for e in history["events"] if e["kind"] == "split"}
    for p in range(len(states[-1]["areas"])):
        live = [s for s in states if p < len(s["areas"]) and s["areas"][p]]
        start, end = live[0], live[-1]
        yield dict(plate=p, parent=parents.get(p), born=start["step"], last_seen=end["step"],
                   observed_steps=end["step"]-start["step"], censored=end == states[-1],
                   birth_cells=start["areas"][p], last_cells=end["areas"][p])


def measure(seed, mode):
    folder = ROOT/mode/f"seed-{seed}"
    history = json.loads((folder/"lifecycle.json").read_text())
    states = history["states"]
    meta = json.loads((folder/"metadata.json").read_text())
    assert len(states) == 25
    assert meta["sea_level_m"] == 0 and meta["nx"] == meta["nz"] == 512
    path = paths(history)
    for name, t in meta["snapshots"].items():
        assert meta["metrics"][name]["transport_errors"] == 0
        with np.load(folder/f"{name}.npz") as data:
            plate = data["plate_id"]
            ids = data["crust_id"]
            assert np.unique(ids).size == ids.size
            np.testing.assert_array_equal(np.bincount(plate.ravel()), states[t]["areas"])
            if name == "start":
                start = dict(data)
            if name == "end":
                end = dict(data)
            if mode == "fixed" and seed in (42,137,2026):
                with np.load(ROOT/"baseline/on"/folder.name/f"{name}.npz") as archived:
                    for k in archived.files:
                        np.testing.assert_array_equal(archived[k], data[k])
    volume = start["thickness_m"].sum()
    ocean_births = 0
    for b in meta["budgets"]:
        assert b["removed"] == b["created"] == sum(b[k] for k in
               ("collision", "subducted", "unsupported", "numerical_removals"))
        assert b["created"] == b["continental_splits"] + b["ocean_births"] + b["numerical_fills"]
        assert b["ocean_births"] == b["breakup_cells"] + b["spreading_births"]
        ocean_births += b["ocean_births"]
        volume += b["created_thickness_m"] - b["removed_thickness_m"] + b["redistributed_thickness_m"]
    np.testing.assert_allclose(volume, end["thickness_m"].sum(), rtol=1e-12)
    # All surviving step-zero IDs, including those that changed owner.
    original = end["birth_step"] == 0
    site = end["crust_id"][original]
    owner = end["plate_id"][original]
    source = start["plate_id"].ravel()[site]
    side = np.sqrt(np.array(states[0]["areas"])[source])
    displacement = np.linalg.norm(path[-1,owner], axis=1)
    travel = np.linalg.norm(np.diff(path, axis=0), axis=-1).sum(0)[owner]
    np.testing.assert_array_equal(end["age_steps"][original], start["age_steps"].ravel()[site]+24)
    z,x = np.where(original)
    np.testing.assert_array_equal((site%512 + path[-1,owner,0])%512, x)
    np.testing.assert_array_equal((site//512 + path[-1,owner,1])%512, z)
    water, distance, escape = water_metrics(end["elevation_m"] > 0)
    (folder/"water.json").write_text(json.dumps(water, indent=2)+"\n")
    np.savez_compressed(folder/"water.npz", distance_cells=distance, escape_clearance_cells=escape)
    sizes = [c["cells"] for c in meta["metrics"]["end"]["components"]]
    initial, final = [set(map(tuple,r["contacts"])) for r in (states[0],states[-1])]
    splits = [e for e in history["events"] if e["kind"]=="split"]
    summary = dict(seed=seed, mode=mode, plates=sum(n>0 for n in states[-1]["areas"]),
                   splits=len(splits), assessments=len(history["events"]), seafloor_births=ocean_births,
                   edge_additions=sum(len(s["gained"]) for s in states),
                   edge_losses=sum(len(s["lost"]) for s in states),
                   new_at_end=len(final-initial), gone_at_end=len(initial-final),
                   survivors=len(source), mean_net_cells=displacement.mean(), mean_travel_cells=travel.mean(),
                   net_pct_width=100*displacement.mean()/512, net_pct_plate=100*(displacement/side).mean(),
                   land_cells=sum(sizes), components=len(sizes), ranked_cells=" ".join(map(str,sizes)),
                   water_median=water["median"], water_p90=water["p90"], water_max=water["maximum"],
                   candidates=len(water["basins"]))
    lives = [dict(seed=seed, mode=mode, **row) for row in lifetimes(history)]
    print(seed, mode, summary["splits"], sizes[:3], len(water["basins"]), flush=True)
    return summary, lives, water, end["elevation_m"], distance, start, states[0]


def plot(seed, fixed, dynamic):
    fig = Figure(figsize=(15, 11), layout="constrained")
    axes = fig.subplots(2,3)
    for i, (name, run) in enumerate([("Fixed",fixed), ("Epochs",dynamic)]):
        s, _, water, elevation, distance, _, _ = run
        im = draw_map(axes[i,0], elevation, f"{name}   /   {s['plates']} plates", **elevation_style(0))
        water_im = draw_map(axes[i,1], np.ma.masked_equal(distance,0), "Distance to land",
                            cmap="Blues", vmin=0,vmax=120)
        axes[i,1].set_facecolor("#32372e")
    fig.colorbar(im, ax=axes[:,0], orientation="horizontal", label="Elevation (m)", extend="both", pad=.025)
    fig.colorbar(water_im, ax=axes[:,1], orientation="horizontal", label="Cells", extend="max", pad=.025)
    basins = dynamic[2]["basins"]
    if basins:
        b = basins[0]
        x,z = b["x"],b["z"]
        gx = (b["gateway_x"]-x+256)%512-256
        gz = (b["gateway_z"]-z+256)%512-256
        radius = max(52, int(max(abs(gx),abs(gz))+b["gateway_width"]/2+6),
                     int(b["basin_width"]*.8))
        label = f"Interior {b['basin_width']:.1f}   /   Exit {b['gateway_width']:.1f} cells"
    else:
        # No basin candidate. Show the most coastline-rich window instead.
        land = dynamic[3] > 0
        coast = (land != np.roll(land,1,0)) | (land != np.roll(land,1,1))
        density = ndimage.uniform_filter(coast.astype(float), 81, mode="wrap")
        z,x = np.unravel_index(density.argmax(), density.shape)
        radius = 52
        label = "Coast detail   /   No candidate"
    u = np.arange(-radius, radius+1)
    window = np.ix_((z+u)%512,(x+u)%512)
    for i, data in enumerate((fixed, dynamic)):
        ax = axes[i,2]
        ax.imshow(data[3][window], interpolation="nearest", **elevation_style(0),
                  extent=(-radius-.5,radius+.5,radius+.5,-radius-.5))
        axes[i,0].scatter(x,z,facecolors="none",edgecolors="black",s=80,lw=1.5)
        ax.set_title(f"Zoom at ({x}, {z})" if not i else label, weight="bold", loc="left", pad=12)
        ax.set(xlabel="x offset", ylabel="z offset")
        if i and basins:
            for xx, zz, width, color in [(0,0,b["basin_width"],"#14254b"),
                                          (gx,gz,b["gateway_width"],"#bf1818")]:
                ax.add_patch(Circle((xx,zz),width/2,fill=False,edgecolor=color,lw=1.7))
                ax.scatter(xx,zz,marker="+",color=color,s=55)
    fig.suptitle(f"Seed {seed}     /     Step 24", weight="bold")
    fig.savefig(ROOT/f"comparison-{seed}.png", dpi=115)


if __name__ == "__main__":
    summaries, lifespans = [], []
    for seed in SEEDS:
        fixed, dynamic = [measure(seed, mode) for mode in ("fixed","epochs")]
        for k in fixed[5]:
            np.testing.assert_array_equal(fixed[5][k], dynamic[5][k])
        assert fixed[6] == dynamic[6]
        plot(seed, fixed, dynamic)
        for result in (fixed, dynamic):
            summaries.append(result[0])
            lifespans.extend(result[1])
    write_csv("summary.csv", summaries)
    write_csv("lifetimes.csv", lifespans)
