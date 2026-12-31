"""Export the same controlled cases used by pytest."""
from pathlib import Path
import sys

import numpy as np

from coarse_world.drainage import route
from coarse_world.fluvial import evolve
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from test_drainage import strip
from test_fluvial import moving_strip


def main(out):
    out.mkdir(exist_ok=True)
    rows = []
    for case, loss in (("closed", 6), ("spill", 1), ("open", 6), ("nested", 2),
                       ("flat", 6), ("corner", 6), ("gateway", 6)):
        h, seeds = strip(case == "nested")
        if case == "open":
            h[1, 1] = 0
        if case in ("corner", "flat"):
            h = np.ones((9, 16))
            h[0, 0] = -1
            if case == "corner":
                h[1:-1, 1:-1] = 3
            seeds = h < 0
        if case == "gateway":
            h = np.full((9, 13), 1000.)
            h[4, 1:9] = -1000
            h[4, 5] = -.01
            seeds = np.zeros_like(h, bool)
            seeds[4, 1] = True
        d = route(h, 0, seeds, loss)
        cut, placed, row = evolve(Grid(*h.shape[::-1]), h, 0, d, np.zeros_like(h), 1)
        after = route(h-cut+placed, 0, seeds, loss)
        np.savez(out/f"{case}.npz", elevation_m=h, **d, loss_rate=loss,
                 erosion_m=cut, deposition_m=placed, marine_after=after["marine"])
        rows.append(dict(case=case, cells=h.size, loss_rate=loss, marine=d["marine"].sum(),
                         after=after["marine"].sum(), evaporation=d["loss"].sum(),
                         runoff_to_sea=d["runoff"][d["marine"]].sum(),
                         overflow=d["overflow"].sum(), **row))
    write_rows(out/"fixtures.csv", rows)
    for history, state in moving_strip(Grid(40, 14)):
        np.savez(out/f"move{state.step}.npz", **history.fields(), elevation_m=history.height,
                 crust_id=state.crust_id)
    write_rows(out/"motion.csv", history.rows)


if __name__ == "__main__":
    main(Path(sys.argv[1])/"fixture")
