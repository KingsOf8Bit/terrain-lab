"""Create the paired review after generating the baseline, instant and world runs."""

import csv
import json
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np

from coarse_world.diagnostics import land_metrics
from coarse_world.render import draw_map, elevation_key, elevation_style

ROOT = Path("../runs/m5")
rows = []
for seed in (42, 137, 2026):
    fig = Figure(figsize=(14, 15), layout="constrained")
    axes = fig.subplots(2, 2)
    cases = ["baseline/assemblies", "instant", "worlds"]
    for case in cases:
        directory = ROOT / case / f"seed-{seed}"
        meta = json.loads((directory / "metadata.json").read_text())
        if case == cases[0]:
            original = meta
        for key in ("nx", "nz", "cell_blocks", "plate_velocity_cells_per_step_xz",
                    "sea_level_m", "elevation_scale_m", "steps", "seed"):
            assert meta[key] == original[key]
        for stage in ("start", "end"):
            with np.load(directory / f"{stage}.npz") as data:
                h = data["elevation_m"]
                assert np.isfinite(h).all()
                if stage == "start":
                    if case == cases[0]:
                        plates = data["plate_id"]
                    np.testing.assert_array_equal(plates, data["plate_id"])
                    initial_volume = data["thickness_m"].sum()
                    if case == "instant":
                        adjusted = h
                        continue
                    if case == "worlds":
                        np.testing.assert_array_equal(h, adjusted)
                    panel = axes[0, int(case == "worlds")]
                    label = "Original assemblies" if case == cases[0] else "Wider hierarchy"
                else:
                    if case == cases[0]:
                        continue
                    panel = axes[1, int(case == "worlds")]
                    label = "Immediate gap births" if case == "instant" else "Extension and breakup"
                    delta = sum(b["created_thickness_m"] - b["removed_thickness_m"]
                                + b["redistributed_thickness_m"] for b in meta["budgets"])
                    np.testing.assert_allclose(initial_volume + delta, data["thickness_m"].sum(),
                                               rtol=1e-12)
                    assert meta["metrics"][stage]["new_floor_transport_errors"] == 0
                    assert int(data["new_ocean"].sum()) == meta["metrics"][stage]["new_floor"]
                m = land_metrics(h > 0)
                assert meta["metrics"][stage]["components"] == m["components"]
                for rank, c in enumerate(m["components"], 1):
                    rows.append(dict(seed=seed, case=case, stage=stage,
                                     land_fraction=m["land_fraction"], rank=rank, **c))
                image = draw_map(panel, h, f"{label}    /    Step {meta['snapshots'][stage]}",
                                 **elevation_style(0))
    elevation_key(fig, axes, image, 0)
    fig.suptitle(f"Seed {seed}   /   Both step 24 maps use the wider hierarchy", weight="bold")
    fig.savefig(ROOT / f"comparison-{seed}.png", bbox_inches="tight", dpi=120)

with (ROOT / "components.csv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

fig = Figure(figsize=(12, 8), layout="constrained")
axes = fig.subplots(2, 2)
for row, case in enumerate(("limited", "sustained")):
    for stage, color in zip(("start", "middle", "end"), ("#44546a", "#cf7118", "#0a817c")):
        with np.load(ROOT / case / f"{stage}.npz") as data:
            center = data["elevation_m"].shape[1] // 2
            x = np.arange(-16, 16)
            line = (0, x + center)
            for col, name in enumerate(("elevation_m", "thickness_m")):
                ax = axes[row, col]
                ax.plot(x + .5, data[name][line], label=stage, color=color,
                        linestyle="--" if stage == "middle" else "-")
                ax.set_title(f"{case.capitalize()}    /    " + ("Elevation (m)" if col == 0
                             else "Crust thickness (m)"), loc="left")
                ax.set_ylim((-3000, 1500) if col == 0 else (0, 42000))
                ax.grid(alpha=.2)
                ax.set_xlabel("Cells from the opening")
                if stage == "end":
                    ocean = data["new_ocean"][line]
                    assert int(ocean.sum()) == (6 if case == "sustained" else 0)
                    if ocean.any():
                        ax.axvspan(-3, 3, color="#47d7c0", alpha=.25, label="New ocean floor")
                    ax.legend(fontsize=9, loc="lower left")
fig.suptitle("Rift controls   /   z = 0 at the north–south join   /   Steps 0, 3, 6", weight="bold")
fig.savefig(ROOT / "rift-sections.png", dpi=130)
