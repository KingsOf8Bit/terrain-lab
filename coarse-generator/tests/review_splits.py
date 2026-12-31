"""Replay every observed plate birth and inspect the actual handoff."""
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.colors import ListedColormap

from coarse_world.epochs import reorganize
from coarse_world.grid import Grid
from coarse_world.subduction import Subduction
from coarse_world.tectonics import advance, initialize, Config

root = Path("../runs/m8")


def review(seed, folder, history):
    grid = Grid()
    state, motion = initialize(grid, seed, Config(reorganize=True, ocean_arcs=True,
                                                   subduction=Subduction()))
    events = []
    for step in range(1, 25):
        history_row = history["states"][step]
        new, b = advance(grid, state, motion)
        before = {k: a.copy() for k,a in vars(new).items() if k != "step"}
        motion = reorganize(grid, state, new, motion, seed, events)
        for k,a in before.items():
            if k not in ("rift_damage", "plate_id"):
                np.testing.assert_array_equal(getattr(new,k), a)
        assert motion.velocity_xz.tolist() == history_row["velocity_xz"]
        for ev in events:
            if ev["step"] == step and ev["kind"] == "split":
                capture(folder, seed, ev, before, new)
        state = new
    assert events == history["events"]
    with np.load(folder/"end.npz") as data:
        for key, a in vars(state).items():
            if key != "step":
                np.testing.assert_array_equal(a, data[key])


def capture(folder, seed, event, before, state):
    d, p = event["daughter"], event["parent"]
    mask = before["plate_id"] == p
    daughter = state.plate_id == d
    assert mask[daughter].all() and daughter.sum() == event["cells"]
    np.savez_compressed(folder/f"handoff-{d}.npz", before=before["plate_id"],
                        after=state.plate_id, damage=state.rift_damage, crust_id=state.crust_id,
                        extension=state.extension, thickness_m=state.thickness_m,
                        crust_type=state.crust_type, province=state.seed_province)
    print(seed, event, "continental fraction of daughter", state.crust_type[daughter].mean(),
          "continental fraction of cut", state.crust_type[mask & (state.rift_damage>=1)].mean())
    # Circular centre lets the same body cross either cut.
    centre = [round(np.angle(np.exp(2j*np.pi*u/512).mean())*512/(2*np.pi)) for u in np.where(mask)]
    r = np.arange(-180,181)
    region = np.ix_((centre[0]+r)%512, (centre[1]+r)%512)
    fig = Figure(figsize=(15,5.7), layout="constrained")
    axs = fig.subplots(1,3)
    palette = ListedColormap(["#e2e9ed","#325c82","#e8753e"])
    for ax, data, title in [(axs[0],mask.astype(int), f"Parent {p} before split"),
                            (axs[2],mask.astype(int)+daughter,f"After split   /   Daughter {d} in orange")]:
        ax.imshow(data[region], interpolation="nearest", cmap=palette, vmin=0, vmax=2)
        ax.set_title(title, loc="left")
    im = axs[1].imshow(np.ma.masked_where(~mask,state.rift_damage)[region], vmin=0,vmax=1.5,
                       cmap="magma", interpolation="nearest")
    axs[1].set_title("Tensile damage   /   Failure at 1", loc="left")
    fig.colorbar(im, ax=axs[1], orientation="horizontal", pad=.035, aspect=40)
    for ax in axs:
        ax.contour(state.crust_type[region], levels=[.5], colors=["#61cdb7"], linewidths=.65)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.suptitle(f"Seed {seed}    /    Step {state.step}    /    Green outlines trace continental crust")
    fig.savefig(folder/f"handoff-{d}.png", dpi=125)


if __name__ == "__main__":
    for s in (root/"seeds.txt").read_text().split():
        folder = root/"epochs"/f"seed-{s}"
        history = json.loads((folder/"lifecycle.json").read_text())
        if any(e["kind"] == "split" for e in history["events"]):
            review(int(s), folder, history)
