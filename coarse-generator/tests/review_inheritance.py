"""Reproduce the pre-extension seed 42 transect and matched compliance control."""

from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from coarse_world.grid import Grid
from coarse_world.transport import ocean_elevation
from coarse_world.tectonics import Config, simulate

out = Path("../runs/m5")
grid = Grid()
z = np.arange(205, 321)
section = (z, 139)
results = []
for enabled in (True, False):
    trace = {}
    frames, forcing, _ = simulate(grid, 42, 24, Config(layout="assemblies", inheritance=enabled, extension=False, raster_only=True), trace)
    state = frames["end"]
    if enabled:
        reference = frames
        motion = forcing.velocity_xz
        with np.load(out / "baseline/assemblies/seed-42/end.npz") as baseline:
            np.testing.assert_array_equal(baseline["elevation_m"], state.elevation())
    else:
        np.testing.assert_array_equal(motion, forcing.velocity_xz)
        np.testing.assert_array_equal(frames["start"].elevation(), reference["start"].elevation())
        for name in frames:
            np.testing.assert_array_equal(frames[name].crust_id, reference[name].crust_id)
    land = state.crust_type[section].astype(bool)
    base = np.full(z.shape, np.nan)
    initial = frames["start"].thickness_m.ravel()[state.crust_id[section][land]]
    base[land] = .14 * (initial - 32000)
    t = state.thickness_m[section]
    raw = np.where(land, .14 * (t - 32000), ocean_elevation(state.age_steps[section], (t - 7000) * .5))
    np.testing.assert_allclose(raw[land], (base + state.uplift_m[section])[land], atol=1e-8)
    results.append((state.elevation()[section], raw, state.uplift_m[section],
                    .14 * trace["thickening_m"][section]))

on, off = results
fig = Figure(figsize=(11, 8), layout="constrained")
axes = fig.subplots(3, 1, sharex=True)
fig.suptitle("Seed 42   /   x = 139   /   Step 24   /   Original layout", weight="bold")
axes[0].plot(z, on[1], color="#8b9baa", label="Unfiltered elevation")
axes[0].plot(z, on[0], color="#006c73", label="Master elevation")
axes[0].plot(z, off[0], "--", color="#cd562a", label="Master, uniform compliance")
axes[1].plot(z, base, label="Starting relief carried by surviving crust")
axes[1].plot(z, on[2], color="#006c73", label="Accumulated collision uplift")
axes[2].plot(z, on[3], label="Final step uplift")
axes[2].plot(z, on[0]-off[0], color="#cd562a", label="Master elevation difference (on − off)")
for ax in axes:
    ax.axvspan(230, 254, color="#b9a379", alpha=.18)
    ax.set_ylabel("Meters")
    ax.grid(alpha=.18)
    ax.legend(fontsize=9, loc="upper right")
axes[2].set_xlabel("z cell   /   shading marks the crest sample")
fig.savefig(out / "section.png", dpi=150)
np.savetxt(out / "section.csv", np.column_stack((z, base, *on, *off)), delimiter=",",
           header="z,base_m,on_master,on_raw,on_accumulated,on_last,off_master,off_raw,off_accumulated,off_last",
           comments="")
crest = (z >= 230) & (z <= 254)
for name, a in zip(["base","master","raw","accum","last","delta"], [base,*on,on[0]-off[0]]):
    print(name, "crest min/mean/max", a[crest].min(), a[crest].mean(), a[crest].max())
