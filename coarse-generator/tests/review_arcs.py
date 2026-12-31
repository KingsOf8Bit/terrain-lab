"""Validate the controlled and paired arc runs. Render from saved arrays."""
import csv
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np

from coarse_world.render import draw_map, elevation_style
from review_subduction import check

root = Path("../runs/m7")


def validate(folder):
    meta, state = check(folder)
    for b in meta["budgets"]:
        assert b["ocean_ocean"] <= b["subducted"]
        assert b["ocean_ocean_thickness_m"] <= b["subducted_thickness_m"]
        assert b["created"] == b["removed"]
    assert not state["arc_m"][state["crust_type"] == 1].any()
    with np.load(folder/"boundary.npz") as data:
        mask = data["ocean_ocean_sources"]
        assert mask.sum() == meta["budgets"][-1]["ocean_ocean"]
        age = np.array(meta["arc_polarity"]["initial_mean_ocean_age"])
        down, up = (data[k][mask] for k in ("downgoing_plate", "overriding_plate"))
        assert np.all((age[down] > age[up]) | ((age[down] == age[up]) & (down > up)))
        assert (data["closing_speed"][mask] > meta["minimum_normal_speed"]).all()
        assert not np.isin(data["subducted_id"][mask], state["crust_id"]).any()
    return meta, state


def control():
    folder = root/"control"
    meta, state = validate(folder)
    el = state["elevation_m"]
    nz, nx = el.shape
    assert all(b["ocean_ocean"] == b["removed"] == nz for b in meta["budgets"])
    assert np.all(state["trench_m"].argmin(axis=1) == nx-3)
    crest = el[:, 10]
    assert crest.min() < 0 < crest.max()
    high, low = crest.argmax(), crest.argmin()
    x = np.arange(-22, 33)
    fig = Figure(figsize=(13, 8), layout="constrained")
    ax = fig.subplot_mosaic([["map", "cross"], ["map", "along"]], width_ratios=[.78,1.22])
    im = ax["map"].imshow(el[:,x], extent=(x.min()-.5,x.max()+.5,nz-.5,-.5),
                          interpolation="nearest", **elevation_style(0))
    ax["map"].axvline(0, color="white", ls=":", label="Export cut")
    ax["map"].set(xlabel="Wrapped x (cells)", ylabel="z (cells)", title="Oceanic control   /   Step 6")
    fig.colorbar(im, ax=ax["map"], orientation="horizontal", pad=.06, label="Elevation (m)")
    for z, name, color in [(high, "Island", "#d07417"), (low, "Submerged", "#7c66c6")]:
        ax["map"].axhline(z, ls="--", color=color)
        ax["cross"].plot(x, el[z,x], label=f"{name} at z = {z}", color=color, lw=2.4)
        ax["along"].scatter(z, crest[z], s=55, color=color, zorder=3)
    ax["cross"].axvline(-3, color="#424c55", ls=":", label="Trench at −3")
    ax["cross"].axvline(10, color="#424c55", ls="--", label="Arc at +10")
    ax["cross"].set(title="Downgoing ocean  →  overriding ocean", xlabel="x from contact (cells)")
    ax["cross"].legend(ncol=2, fontsize=9)
    ax["along"].plot(crest, color="#075678", lw=2)
    ax["along"].fill_between(np.arange(nz), crest, 0, where=crest>0, interpolate=True, color="#dbbf78")
    ax["along"].set(title="Along the volcanic arc at x = 10", xlabel="z (cells)")
    for panel in [ax["cross"], ax["along"]]:
        panel.set_ylabel("Elevation (m)")
        panel.axhline(0, color="black", lw=.8)
        panel.grid(alpha=.18)
    fig.savefig(folder/"profiles.png", dpi=135)
    np.savetxt(folder/"cross.csv", np.column_stack([x, el[high,x], el[low,x], state["trench_m"][high,x],
               state["arc_m"][high,x], state["arc_m"][low,x]]), delimiter=",", comments="",
               header=f"x,island_z{high}_m,submerged_z{low}_m,trench_m,island_arc_m,submerged_arc_m")


def regional(folder, seed, meta, on, off):
    with np.load(folder/"boundary.npz") as data:
        mask = data["ocean_ocean_sources"]
        if not mask.any():
            print(seed, "no eligible final oceanic contacts")
            return
        z, x = np.where(mask)
        vx, vz = np.array(meta["plate_velocity_cells_per_step_xz"])[data["downgoing_plate"][mask]].T
        dx, dz = data["normal_x"][mask], data["normal_z"][mask]
    nz, nx = on["arc_m"].shape
    x, z = (x+vx) % nx, (z+vz) % nz
    s = np.arange(-18, 25)
    xx = (x[:,None] + np.rint(s*dx[:,None]).astype(int)) % nx
    zz = (z[:,None] + np.rint(s*dz[:,None]).astype(int)) % nz
    score = on["arc_m"][zz[:,28],xx[:,28]] - on["trench_m"][zz[:,15],xx[:,15]]
    i = np.argmax(score)
    line = zz[i], xx[i]
    r = np.arange(-34, 35)
    window = np.ix_((z[i]+r) % nz, (x[i]+r) % nx)
    fig = Figure(figsize=(14,7), layout="constrained")
    axes = fig.subplot_mosaic([["map","cross"],["map","terms"]])
    im = axes["map"].imshow(on["elevation_m"][window], extent=(-34.5,34.5,34.5,-34.5),
                            **elevation_style(0), interpolation="nearest")
    axes["map"].plot(s*dx[i], s*dz[i], color="black", lw=1)
    axes["map"].scatter(0,0, s=22, color="black")
    axes["map"].set(title=f"Seed {seed}   /   Contact at ({x[i]}, {z[i]})",
                    xlabel="x offset (cells)", ylabel="z offset (cells)")
    fig.colorbar(im, ax=axes["map"], orientation="horizontal", pad=.06, label="Elevation (m)")
    values = dict(distance=s, x=xx[i], z=zz[i])
    for data, key, panel, label, color, name in [
        (off,"elevation_m","cross","Off","#78717c","off_m"),
        (on,"elevation_m","cross","On","#006589","on_m"),
        (on,"trench_m","terms","Trench","#2b71b0","trench_m"),
        (on,"arc_m","terms","Oceanic arc","#c65c17","arc_m")]:
        values[name] = data[key][line]
        axes[panel].plot(s, values[name], label=label, color=color, lw=2)
    for panel in ("cross","terms"):
        axes[panel].axhline(0, color="black", lw=.7)
        axes[panel].axvline(0, color="black", ls=":", lw=1)
        axes[panel].legend()
        axes[panel].grid(alpha=.2)
    axes["cross"].set_ylabel("Elevation (m)")
    axes["terms"].set_ylabel("Contribution (m)")
    axes["terms"].set_xlabel("Distance toward overriding plate (cells)")
    fig.savefig(folder/"section.png", dpi=130)
    np.savetxt(folder/"section.csv", np.column_stack(list(values.values())), delimiter=",",
               comments="", header=",".join(values))


def compare(seed):
    folder = root/"on"/f"seed-{seed}"
    control_path = root/"off"/folder.name
    m, off = check(control_path)
    meta, on = validate(folder)
    assert meta["plate_velocity_cells_per_step_xz"] == m["plate_velocity_cells_per_step_xz"]
    assert meta["config"] == dict(m["config"], ocean_arcs=True)
    for stage in ("start", "middle", "end"):
        with np.load(root/"baseline/on"/folder.name/f"{stage}.npz") as saved, \
             np.load(control_path/f"{stage}.npz") as data:
            for k in saved.files:
                np.testing.assert_array_equal(saved[k], data[k])
            assert not data["arc_m"].any()
            if stage == "start":
                with np.load(folder/"start.npz") as start:
                    for k in data.files:
                        np.testing.assert_array_equal(data[k], start[k])
    arc = on["arc_m"]
    el = on["elevation_m"]
    delta = el - off["elevation_m"]
    emerged = (el > 0) & (el - arc <= 0)
    np.savez_compressed(folder/"change.npz", delta_m=delta, arc_m=arc, emerged=emerged)
    fig = Figure(figsize=(14, 12), layout="constrained")
    axes = fig.subplots(2, 2)
    for ax, name, data in zip(axes[0], ("Off", "On"), (off, on)):
        im = draw_map(ax, data["elevation_m"], f"Seed {seed}   /   Oceanic arcs {name.lower()}",
                      **elevation_style(0))
    fig.colorbar(im, ax=axes[0,:], orientation="horizontal", pad=.03, aspect=50,
                 label="Elevation (m)", extend="both")
    for ax, field, title, cmap, low, high in [
        (axes[1,0], delta, "On minus off, including transport changes", "RdBu_r", -5600, 5600),
        (axes[1,1], arc, "Volcanic contribution alone", "inferno", 0, 5600)]:
        im = draw_map(ax, field, title, cmap=cmap, vmin=low, vmax=high)
        fig.colorbar(im, ax=ax, orientation="horizontal", pad=.03, aspect=35, label="Metres", extend="both")
    fig.savefig(root/f"comparison-{seed}.png", dpi=135)
    regional(folder, seed, meta, on, off)
    return dict(seed=seed, subducted_oo=sum(b["ocean_ocean"] for b in meta["budgets"]),
                final_oo=meta["budgets"][-1]["ocean_ocean"], arc_cells=int((arc>0).sum()),
                emerged=int(emerged.sum()), submerged=int(((arc>0)&(el<=0)).sum()),
                changed_ids=int((on["crust_id"] != off["crust_id"]).sum()))


if __name__ == "__main__":
    control()
    rows = [compare(seed) for seed in (42, 137, 2026)]
    with (root/"summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(rows)
