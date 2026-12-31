"""Replay the archived section and isolate a collision normalization change."""
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from coarse_world.grid import Grid
from coarse_world.render import elevation_style
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, advance, initialize

root = Path("../runs/m7")
archive = root / "baseline/on/seed-2026"
out = root / "highland"
out.mkdir(exist_ok=True)
grid = Grid()
roi = np.s_[:81, 30:121]


def replay(mode):
    state, forcing = initialize(grid, 2026, Config(collision=mode, subduction=Subduction()))
    history = []
    increments = np.zeros(25 * grid.nx * grid.nz, dtype=np.uint8)
    loss = 0
    for step in range(1, 25):
        trace = {}
        before = state.thickness_m.sum()
        state, b = advance(grid, state, forcing, trace)
        np.testing.assert_allclose(state.thickness_m.sum(), before + b["created_thickness_m"]
                                   - b["removed_thickness_m"] + b["redistributed_thickness_m"], rtol=1e-12)
        loss += b["cap_loss_m"]
        increments[state.crust_id] += trace["thickening_m"] >= 100
        # Both types can be active at a multi-way contact.
        mixed = np.zeros(grid.shape, bool)
        z, x = np.where(trace["subducted_id"] >= 0)
        dx, dz = forcing.velocity_xz[trace["downgoing_plate"][z, x]].T
        mixed[grid.index(x+dx, z+dz)] = True
        history.append([(trace["collision_load_m"] > 0)[roi], mixed[roi]])
    history = np.asarray(history)
    fields = dict(elevation_m=state.elevation(), uplift_m=state.uplift_m, belt_m=state.belt_m,
                  thickness_m=state.thickness_m, trench_m=state.trench_m,
                  increments=increments[state.crust_id], plate_id=state.plate_id,
                  crust_type=state.crust_type, crust_id=state.crust_id)
    np.savez_compressed(out / f"{mode}.npz", **fields, contacts=history)
    print(mode, "world unretained thickness sum", round(loss))
    for k in ("uplift_m", "elevation_m", "increments"):
        print(k, np.round(fields[k][38, 90:103], 1))
    return fields, history


base, events = replay("structured")
trial, other = replay("limited-support")
with np.load(archive/"end.npz") as saved:
    for k in base.keys() - {"increments"}:
        np.testing.assert_array_equal(base[k], saved[k])
for k in ("plate_id", "crust_id", "crust_type", "belt_m", "trench_m"):
    np.testing.assert_array_equal(base[k], trial[k])
np.testing.assert_array_equal(events, other)
assert trial["uplift_m"][38,99] < .1 * base["uplift_m"][38,99]
core = np.s_[34:43, 66:90]
assert np.median(trial["elevation_m"][core]) > .95 * np.median(base["elevation_m"][core])
for fields in (base, trial):
    t = fields["thickness_m"][roi]
    gain = fields["uplift_m"][roi] / .14
    print("65 km", (t >= 65000).sum(), "within 1m of 55%", (np.abs(.55*(t-gain)-gain)<1).sum(),
          "core median elevation, uplift, steps", [np.median(fields[k][core])
          for k in ("elevation_m", "uplift_m", "increments")],
          "raw max", fields["elevation_m"][roi].max(), "above display", (fields["elevation_m"][roi]>6000).sum())

# Extend the original section past the far flank. Trace the highland north
# to south through the same crest, then inspect the straight edge at z=38.
with np.load(archive/"boundary.npz") as trace:
    s = np.arange(-22, 65)
    x = 59 + np.rint(s*trace["normal_x"][33,59]).astype(int)
    z = 33 + np.rint(s*trace["normal_z"][33,59]).astype(int)
original = np.loadtxt(archive/"section.csv", delimiter=",", skiprows=1)
np.testing.assert_array_equal(original[:, 1:3], np.column_stack([x, z])[:len(original)])
lines = [("Across", s, x, z), ("Along", np.arange(81), np.full(81, 77), np.arange(81)),
         ("East flank", np.arange(80,111), np.arange(80,111), np.full(31, 38))]
colors = ["#095993", "#752c70", "#ad480f"]
fig = Figure(figsize=(16, 10), layout="constrained")
axes = fig.subplots(4, 3, sharex="col", sharey="row")
keys = ("elevation_m", "uplift_m", "belt_m", "thickness_m")
for col, (title, d, x, z) in enumerate(lines):
    values = dict(distance=d, x=x, z=z)
    for row, (key, label) in enumerate(zip(keys, ("Elevation (m)", "Collision uplift (m)",
                                                  "Subduction uplift (m)", "Crust thickness (m)"))):
        ax = axes[row,col]
        for name, data, color, ls in [("Baseline", base, "#263b55", "-"),
                                       ("Limited support", trial, "#dd633e", "--")]:
            values[f"{name.lower().replace(' ','_')}_{key}"] = data[key][z,x]
            ax.plot(d, data[key][z,x], color=color, ls=ls, lw=1.8, label=name)
        if not col:
            ax.set_ylabel(label)
        ax.grid(alpha=.2)
    axes[0,col].set_title(title, color=colors[col], weight="bold")
    axes[-1,col].set_xlabel(["Distance from (59, 33) in cells", "z at x = 77", "x at z = 38"][col])
    np.savetxt(out/(title.lower().replace(" ","_")+".csv"), np.column_stack(list(values.values())),
               header=",".join(values), comments="", delimiter=",")
axes[0,0].legend()
fig.savefig(out/"profiles.png", dpi=125)

fig = Figure(figsize=(15, 9), layout="constrained")
axes = fig.subplots(2,3)
extent = (29.5,120.5,80.5,-.5)
for ax, data, title, style in [
    (axes[0,0], base["elevation_m"], "Baseline  /  Profile locations", elevation_style(0)),
    (axes[0,1], trial["elevation_m"], "Limited support", elevation_style(0)),
    (axes[0,2], trial["elevation_m"]-base["elevation_m"], "Trial minus baseline", dict(cmap="RdBu_r",vmin=-3000,vmax=3000)),
    (axes[1,0], base["uplift_m"], "Collision history  /  Uplift", dict(cmap="magma",vmin=0,vmax=3300)),
    (axes[1,1], base["belt_m"], "Subduction history  /  Active uplift", dict(cmap="magma",vmin=0,vmax=1800)),
    (axes[1,2], base["increments"], "Steps with ≥100 m thickening per ID", dict(cmap="viridis",vmin=0,vmax=24))]:
    ax.set_title(title, loc="left")
    im = ax.imshow(data[roi], extent=extent, interpolation="nearest", **style)
    fig.colorbar(im, ax=ax, orientation="horizontal", pad=.07, aspect=38,
                 label="Steps" if ax is axes[1,2] else "Metres", extend="both")
for (name, _, x, z), c in zip(lines, colors):
    axes[0,0].plot(x, z, color=c, label=name, lw=1.8)
axes[0,0].legend(loc="lower left", fontsize=8)
for i in (0,1):
    ax = axes[1,i]
    step, z, x = np.where(events[:,i])
    im = ax.scatter(x+30,z,c=step+1,cmap="winter",s=6,vmin=1,vmax=24)
    ax.set(xlim=extent[:2],ylim=extent[2:])
fig.colorbar(im, ax=axes[1,:2], label="Active contact step (latest on top)", ticks=[1,6,12,18,24])
fig.savefig(out/"history.png", dpi=130)
