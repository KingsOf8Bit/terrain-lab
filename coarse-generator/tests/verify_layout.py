"""Verify the paired map review runs and write a compact comparison."""

import csv
import json
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np

from coarse_world.render import draw_map, elevation_key, elevation_style


ROOT = Path("../runs/m4")
ARMS = ("legacy", "response", "assemblies")


def compare(seed):
    paths = {arm: ROOT / arm / f"seed-{seed}" for arm in ("baseline", *ARMS)}
    original = json.loads((paths["baseline"] / "metadata.json").read_text())
    fig = Figure(figsize=(13, 14), layout="constrained")
    axes = fig.subplots(2, 2)
    rows = []
    for arm in ARMS:
        path = paths[arm]
        meta = json.loads((path / "metadata.json").read_text())
        for key in ("seed", "nx", "nz", "cell_blocks", "sea_level_m", "steps",
                    "plate_velocity_cells_per_step_xz", "elevation_scale_m"):
            assert meta[key] == original[key]
        if arm == "legacy":
            assert meta["budgets"] == original["budgets"]
        with np.load(path / "boundary.npz") as events:
            for key in ("gaps", "overlaps"):
                budget_key = "gaps" if key == "gaps" else "overlap_cells"
                assert events[key].sum() == sum(b[budget_key] for b in meta["budgets"])
            arrivals = events["arrivals"]
            hits = events["gaps"]
        for stage, step in meta["snapshots"].items():
            with np.load(path / f"{stage}.npz") as data, np.load(
                    paths["baseline"] / f"{stage}.npz") as baseline:
                if arm == "legacy" or (arm == "response" and step == 0):
                    for key in baseline.files:
                        np.testing.assert_array_equal(data[key], baseline[key])
                if step == 0 or arm == "response":
                    np.testing.assert_array_equal(data["plate_id"], baseline["plate_id"])
                if stage == "end":
                    np.testing.assert_array_equal(arrivals == 0, data["age_steps"] == 0)
                    if arm != "legacy":
                        assert (data["thickness_m"] < 65000).all()
                if stage == "middle":
                    continue
                # A one-cell ownership sliver may contain either original or
                # gap-born parcels. Check the actual origin, not its color.
                plates = data["plate_id"]
                thin = np.logical_or.reduce([
                    (plates != np.roll(plates, 1, axis)) &
                    (plates != np.roll(plates, -1, axis)) for axis in (0, 1)])
                ids = data["crust_id"]
                born = ids >= ids.size
                assert (hits.ravel()[ids[born] % ids.size] > 0).all()
                slivers = dict(thin_plate_cells=int(thin.sum()),
                               thin_plate_gap_fill=int((thin & born).sum()))
                if arm != "response":
                    title = "Original" if arm == "legacy" else "Assemblies + inherited structure"
                    ax = axes[int(arm == "assemblies"), int(stage == "end")]
                    image = draw_map(ax, data["elevation_m"], f"{title}    /    Step {step}",
                                     **elevation_style(meta["sea_level_m"]))
                assert np.isfinite(data["elevation_m"]).all()
            metrics = meta["metrics"][stage].copy()
            assert metrics["new_floor_transport_errors"] == 0
            components = metrics.pop("components")
            row = dict(seed=seed, variant=arm, step=step, **metrics, **slivers)
            for rank in range(1, 6):
                row[f"cells_{rank}"] = components[rank-1]["cells"] if rank <= len(components) else 0
            for axis in ("x", "z"):
                row[f"loop_{axis}_ranks"] = " ".join(str(i) for i, c in
                    enumerate(components, 1) if c[f"loop_{axis}"]) or "none"
            rows.append(row)
    elevation_key(fig, axes, image, original["sea_level_m"])
    fig.suptitle(f"Continental layout    /    Seed {seed}", weight="bold")
    fig.savefig(ROOT / f"comparison-{seed}.png", dpi=120, bbox_inches="tight")
    return rows


if __name__ == "__main__":
    rows = [row for seed in (42, 137, 2026) for row in compare(seed)]
    with (ROOT / "comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified {len(rows)} comparisons in {ROOT.resolve()}")
