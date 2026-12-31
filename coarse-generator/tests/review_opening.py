"""Replay gate 5 to audit the upper-right opening before subduction."""

import csv
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np

from coarse_world.grid import Grid
from coarse_world.render import elevation_style
from coarse_world.tectonics import Config, initialize, advance

root = Path("../runs/m6")
out = root / "opening"
out.mkdir(exist_ok=True)
grid = Grid()
world, forcing = initialize(grid, 2026, Config(raster_only=True))
region = np.s_[:128, 280:512]
first = np.zeros(grid.shape, dtype=int)
events = []
for step in range(1, 25):
    trace = {}
    previous = world
    world, budget = advance(grid, world, forcing, trace)
    rupture = trace["breakup"]
    first[rupture & (first == 0)] = step
    for z, x in zip(*np.where(rupture)):
        if z < 128 and x >= 280:
            events.append((step, x, z, previous.extension[z, x], previous.thickness_m[z, x]))
    if step in (12, 24):
        name = "middle" if step == 12 else "end"
        with np.load(root / f"baseline/worlds/seed-2026/{name}.npz") as saved:
            for key in saved.files:
                a = world.elevation() if key == "elevation_m" else getattr(world, key, None)
                if a is not None:
                    np.testing.assert_array_equal(a, saved[key])
with (out / "breakup.csv").open("w") as f:
    writer = csv.writer(f)
    writer.writerow(["step", "x", "z", "prior_log_stretch", "prior_thickness_m"])
    writer.writerows(events)
print("regional ruptures", len(events), "first", events[:8])
print("section", [event[:3] for event in events if event[2] == 40])
a, b = [dict(np.load(root / f"baseline/{arm}/seed-2026/end.npz"))
        for arm in ("instant", "worlds")]
delta = b["elevation_m"] - a["elevation_m"]
np.savez_compressed(out / "regional.npz", delta_m=delta[region],
                    breakup_step=first[region], birth_source=world.birth_source[region],
                    birth_step=world.birth_step[region])
fig = Figure(figsize=(14, 9), layout="constrained")
axes = fig.subplots(2, 2)
for ax, data, title, style in [
    (axes[0,0], a["elevation_m"], "Immediate ocean fill (m)", elevation_style(0)),
    (axes[0,1], b["elevation_m"], "Continental extension (m)", elevation_style(0)),
    (axes[1,0], delta, "Extension minus immediate fill (m)", dict(cmap="RdBu_r", vmin=-3500, vmax=3500)),
    (axes[1,1], np.ma.masked_equal(first, 0), "First breakup at site (step)",
     dict(cmap="viridis", vmin=1, vmax=24))]:
    ax.set_facecolor("#dce3eb")
    im = ax.imshow(data[region], extent=(279.5,511.5,127.5,-.5), interpolation="nearest", **style)
    ax.set_title(title, loc="left")
    ax.axhline(40, color="black", ls="--", lw=.8)
    fig.colorbar(im, ax=ax, orientation="horizontal", pad=.07, aspect=40)
fig.suptitle("Gate 5   /   Seed 2026   /   Step 24   /   Dashed line at z = 40", weight="bold")
fig.savefig(out / "region.png", dpi=120)

fig = Figure(figsize=(14, 8), layout="constrained")
axs = fig.subplots(3, 2, sharex="col", sharey="row")
for row, (key, label) in enumerate([("elevation_m","Elevation (m)"), ("thickness_m","Thickness (m)"),
                                    ("extension","Log stretch")]):
    ax, control = axs[row]
    for data, name in [(a, "Immediate"), (b, "Extension")]:
        ax.plot(np.arange(280,512), data[key][40,280:], label=name)
    ax.set_ylabel(label)
    for stage in ("start", "end"):
        with np.load(root / f"baseline/limited/{stage}.npz") as ref:
            control.plot(np.arange(80,112), ref[key][0,80:112], label=stage)
    for panel in (ax, control):
        panel.grid(alpha=.2)
        if row == 0:
            panel.legend()
        if row == 2:
            panel.set_xlabel("x (cells)")
axs[0,0].set_title("Seed 2026   /   z = 40   /   Step 24")
axs[0,1].set_title("Failed rift   /   z = 0   /   Steps 0 and 6")
fig.savefig(out / "section.png", dpi=120)
