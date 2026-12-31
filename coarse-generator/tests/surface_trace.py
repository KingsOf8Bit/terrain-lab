"""Replay review with passive observation of sediment sources and sea access."""
from pathlib import Path
import sys

import numpy as np

from coarse_world import review, fluvial
from coarse_world.horizon import write_rows

# Material IDs of M15 limiting cells and the cadence-sensitive second mouth.
SITES = {2026: [2759241, 160883], 1103: [145278]}
Base = fluvial.History
solve = fluvial.evolve


class Trace(Base):
    def advance(self, old, state, motion, trace, substeps):
        self.state = state
        self.before = None
        self.landmarks = [(key, int(i)) for key in SITES[seed]
                          for i in np.flatnonzero(state.crust_id == key)]
        self.samples = []
        fluvial.evolve = self.observe
        try:
            super().advance(old, state, motion, trace, substeps)
        finally:
            fluvial.evolve = solve
        after = fluvial.connected(self.height, self.datum, self.seeds)
        pocket = self.before & ~after & (self.height <= self.datum)
        changes.append(dict(step=state.step, pre=self.before.sum(), post=after.sum(),
                            isolated=pocket.sum(), exposed=(self.before & ~after).sum()-pocket.sum(),
                            flooded=(~self.before & after).sum(), seed=self.seeds.argmax(),
                            seed_wet=after[self.seeds].sum()))
        if pocket.sum() > 10 or state.step in (24, 96, 160, 192):
            np.savez_compressed(folder/f"event{state.step}.npz", pocket=pocket, pre=self.pre,
                                post=self.height, before=self.before, after=after,
                                seeds=self.seeds, province=state.seed_province,
                                flow=self.used, mouth=self.used_mouth)
        records.extend(self.samples)

    def observe(self, grid, h, datum, d, province, dt, p):
        if self.before is None:
            self.before, self.pre = d["marine"], h
            self.used = np.zeros_like(h)
            self.used_mouth = np.zeros_like(h)
        self.used += dt*(d["runoff"]-d["loss"])
        self.used_mouth += dt*np.where(d["marine"], d["runoff"], 0)
        self.seeds = d["seeds"]
        parts = {}
        eroded, placed, row = solve(grid, h, datum, d, province, dt, p, details=parts)
        for key, i in self.landmarks:
            z, x = divmod(i, grid.nx)
            self.samples.append(dict(step=self.state.step, sub=len(self.rows) % round(1/dt),
                site=key, z=z, x=x, base=self.base.flat[i]-datum, pre=h.flat[i]-datum,
                cover=self.stock.flat[i], cut=self.cut.flat[i],
                erosion=eroded.flat[i], deposition=placed.flat[i],
                **{k: v[i] for k, v in parts.items()},
                **{k: d[k].flat[i] for k in ("marine", "runoff", "lake_depth_m", "overflow")}))
        return eroded, placed, row


if __name__ == "__main__":
    seed = int(sys.argv[sys.argv.index("--seed")+1])
    folder = Path(sys.argv[sys.argv.index("--out")+1])
    records, changes = [], []
    fluvial.History = Trace
    review.main()
    write_rows(folder/"parcels.csv", records)
    write_rows(folder/"connectivity.csv", changes)
