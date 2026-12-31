"""Check the designation at every tectonic step, including unsaved frames."""
import json
from pathlib import Path
import sys

import numpy as np

from coarse_world import tectonics, epochs
from coarse_world.drainage import ocean_seed
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.resistance import respond
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coarse_world.water import marine_mask


def main(root, seed):
    base = Path("../runs/m15/creep")/str(seed)
    history = json.loads((base/"history.json").read_text())
    datum = history["datum"]
    g = Grid()
    cfg = tectonics.Config(subduction=Subduction(), ocean_arcs=True, reorganize=True)
    state, drive = tectonics.initialize(g, seed, cfg, processes=Processes(**history["options"]))
    observations = []
    events = []
    for t, frame in enumerate(history["states"]):
        if t:
            old = state
            state, _ = tectonics.advance(g, old, motion, {})
            drive = epochs.reorganize(g, old, state, drive, seed, events, 24,
                                      realized=motion.velocity_xz, sustained=True)
        motion = respond(g, state, drive, .06)
        np.testing.assert_array_equal(motion.velocity_xz, frame["velocity_xz"])
        h = state.elevation()
        sea = marine_mask(h, datum)
        designated = ocean_seed(h, datum)
        index = np.where(sea, h, np.inf).argmin()
        assert designated.sum() == 1 and designated.flat[index]
        if t in history["snapshots"]:
            with np.load(base/f"t{t}.npz") as a:
                np.testing.assert_array_equal(h, a["tectonic_m"])
        observations.append(dict(step=t, site=index, tied=(sea & (h == h.flat[index])).sum()))
    assert events == history["events"]
    write_rows(root/f"seeds-{seed}.csv", observations)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))
