"""Check matched gate 6 runs and render signed changes and regional sections."""

import csv
import json
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np

from coarse_world.render import draw_map, elevation_style

ROOT = Path("../runs/m6")
SINKS = ("collision", "subducted", "unsupported", "numerical_removals")


def check(path):
    meta = json.loads((path / "metadata.json").read_text())
    births = dict(np.load(path / "births.npz"))
    ids = births["crust_id"]
    assert np.unique(ids).size == ids.size
    volume = np.load(path / "start.npz")["thickness_m"].sum()
    for b in meta["budgets"]:
        source = births["birth_source"][births["birth_step"] == b["step"]]
        np.testing.assert_array_equal(np.bincount(source, minlength=5),
                                      [0, b["spreading_births"], b["breakup_cells"],
                                       b["numerical_fills"], b["continental_splits"]])
        assert b["removed"] == sum(b[k] for k in SINKS)
        assert b["created"] == b["continental_splits"] + b["numerical_fills"] + b["ocean_births"]
        assert b["ocean_births"] == b["breakup_cells"] + b["spreading_births"]
        np.testing.assert_allclose(b["removed_thickness_m"],
                                   sum(b[k+"_thickness_m"] for k in SINKS), rtol=1e-12)
        volume += b["created_thickness_m"] - b["removed_thickness_m"] + b["redistributed_thickness_m"]
    end = dict(np.load(path / "end.npz"))
    np.testing.assert_allclose(end["thickness_m"].sum(), volume, rtol=1e-12)
    assert meta["metrics"]["end"]["new_floor_transport_errors"] == 0
    assert not end["trench_m"][end["crust_type"] == 1].any()
    assert not end["belt_m"][end["crust_type"] == 0].any()
    for stage, step in meta["snapshots"].items():
        with np.load(path / f"{stage}.npz") as data:
            birth = data["birth_step"]
            alive = birth > 0
            indices = np.searchsorted(ids, data["crust_id"][alive])
            for key in ("crust_id", "birth_step", "birth_source", "crust_type", "plate_id"):
                np.testing.assert_array_equal(data[key][alive], births[key][indices])
            assert (birth <= step).all()
            np.testing.assert_array_equal(birth == 0, data["birth_source"] == 0)
            np.testing.assert_array_equal(data["new_ocean"], np.isin(data["birth_source"], [1, 2]))
            ocean = data["new_ocean"]
            np.testing.assert_array_equal(data["age_steps"][ocean], step - birth[ocean])
    return meta, end


def cross_section(folder, seed, on, off, delta):
    # Pick a final mixed contact with both features intact, using the
    # strongest paired signal along the local ocean-to-continent normal.
    event = dict(np.load(folder / "boundary.npz"))
    z, x = np.where(event["downgoing_plate"] >= 0)
    dx, dz = event["normal_x"][z, x], event["normal_z"][z, x]
    s = np.arange(-22, 29)
    xx = (x[:, None] + np.rint(dx[:, None] * s).astype(int)) % delta.shape[1]
    zz = (z[:, None] + np.rint(dz[:, None] * s).astype(int)) % delta.shape[0]
    signal = delta[zz, xx]
    score = signal[:, (s >= 4) & (s <= 18)].sum(1) - signal[:, (s >= -6) & (s <= 0)].sum(1)
    i = np.argmax(score)
    line = zz[i], xx[i]
    fig = Figure(figsize=(13, 7), layout="constrained")
    axes = fig.subplot_mosaic([["map","height"],["map","terms"]])
    ax = axes["map"]
    local = np.arange(-36, 37)
    tile = delta[np.ix_((z[i]+local) % delta.shape[0], (x[i]+local) % delta.shape[1])]
    im = ax.imshow(tile, cmap="RdBu_r", vmin=-1800, vmax=1800,
                   extent=(-36.5,36.5,36.5,-36.5), interpolation="nearest")
    ax.plot(dx[i]*s, dz[i]*s, color="black", lw=1)
    ax.scatter([0], [0], marker="o", s=22, color="black")
    ax.set_title(f"Seed {seed}   /   Source at x = {x[i]}, z = {z[i]}")
    ax.set_xlabel("x offset (cells)")
    ax.set_ylabel("z offset (cells)")
    fig.colorbar(im, ax=ax, orientation="horizontal", pad=.06, label="On minus off (m)")
    axes["height"].plot(s, off["elevation_m"][line], color="#627383", label="Off")
    axes["height"].plot(s, on["elevation_m"][line], color="#007471", label="On")
    axes["height"].set_ylabel("Elevation (m)")
    for key, title, color in [("trench_m","Trench","#1662ab"), ("belt_m","Belt","#bc4626"),
                              ("uplift_m","Accumulated collision","#594b87")]:
        axes["terms"].plot(s, on[key][line], label=title, color=color)
    axes["terms"].set_ylabel("Contribution (m)")
    axes["terms"].set_xlabel("Distance along normal toward overriding plate (cells)")
    for panel in ("height","terms"):
        axes[panel].axvline(0, color="black", ls=":", lw=1)
        axes[panel].legend(fontsize=9)
        axes[panel].grid(alpha=.2)
    fig.savefig(folder / "section.png", dpi=125)
    np.savetxt(folder / "section.csv", np.column_stack([s, xx[i], zz[i], off["elevation_m"][line],
               on["elevation_m"][line], on["trench_m"][line], on["belt_m"][line], on["uplift_m"][line]]),
               header="distance_cells,x,z,off_m,on_m,trench_m,belt_m,collision_m", comments="", delimiter=",")


def review(seed):
    paths = [ROOT / mode / f"seed-{seed}" for mode in ("off", "on")]
    (meta_off, off), (meta, on) = map(check, paths)
    assert meta["plate_velocity_cells_per_step_xz"] == meta_off["plate_velocity_cells_per_step_xz"]
    for a, b in zip(meta_off["budgets"], meta["budgets"], strict=True):
        assert a["subducted"] == 0
        assert a["unsupported"] == b["unsupported"] + b["subducted"]
        assert a["numerical_removals"] == b["numerical_removals"]
        assert a["collision"] == b["collision"]
    for stage in ("start", "middle", "end"):
        with np.load(paths[0]/f"{stage}.npz") as a, np.load(paths[1]/f"{stage}.npz") as b:
            for key in a.files:
                if stage == "start" or key not in ("elevation_m","depth_m","trench_m","belt_m"):
                    np.testing.assert_array_equal(a[key], b[key])
            delta = b["elevation_m"] - a["elevation_m"]
            np.testing.assert_allclose(delta, b["trench_m"]+b["belt_m"], atol=1e-9, rtol=0)
    with np.load(ROOT / "baseline/worlds" / f"seed-{seed}/start.npz") as original:
        with np.load(paths[1] / "start.npz") as start:
            for key in original.files:
                np.testing.assert_array_equal(start[key], original[key])
    assert delta.min() < 0 < delta.max()
    fig = Figure(figsize=(16, 6.5), layout="constrained")
    left, right, diff = fig.subplots(1, 3)
    for ax, state, mode in [(left, off, "Off"), (right, on, "On")]:
        title = f"Seed {seed}   /   Step 24   /   Subduction off" if mode == "Off" else "Subduction on"
        im = draw_map(ax, state["elevation_m"], title, **elevation_style(0))
    fig.colorbar(im, ax=[left,right], orientation="horizontal", pad=.04, aspect=45,
                 label="Elevation (m)", extend="both")
    im = draw_map(diff, delta, "On minus off", cmap="RdBu_r", vmin=-1800, vmax=1800)
    fig.colorbar(im, ax=diff, orientation="horizontal", pad=.04, label="Signed change (m)")
    fig.savefig(ROOT / f"comparison-{seed}.png", dpi=135, bbox_inches="tight")
    np.savez_compressed(paths[1] / "change.npz", delta_m=delta,
                        trench_m=on["trench_m"], belt_m=on["belt_m"])
    cross_section(paths[1], seed, on, off, delta)
    return [dict(seed=seed, mode=mode, **b) for mode, m in [("off",meta_off), ("on",meta)]
            for b in m["budgets"]]


if __name__ == "__main__":
    rows = [row for seed in (42, 137, 2026) for row in review(seed)]
    with (ROOT / "budgets.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified {len(rows)} steps and all paired snapshots.")
