"""Interleave serial kernel timings on identical saved 512² surfaces."""
from dataclasses import replace
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from coarse_world import drainage, fluvial
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from surface_checks import archived


def main(root):
    old, river = archived(root)
    rows = []
    for seed in ("2026", "1103"):
        path = root/"archive"/seed
        config = json.loads((path/"config.json").read_text())
        dt = config["dt"]
        datum = config["datum"]
        stages = [("archive", old, river, river.Parameters(**config["surface_model"])),
                  ("fixed", drainage, fluvial, fluvial.Parameters(**config["surface_model"])),
                  ("area", drainage, fluvial, replace(fluvial.Parameters(**config["surface_model"]),
                                                      area_settling=True))]
        for step in (96, 192):
            with np.load(path/f"event{step}.npz") as data:
                h, province, seeds = data["pre"], data["province"], data["seeds"]
            for n in range(7):
                for arm, mod, model, p in stages[n%3:]+stages[:n%3]:
                    start = perf_counter()
                    d = mod.route(h, datum, seeds)
                    routed = perf_counter()
                    model.evolve(Grid(), h, datum, d, province, dt, p)
                    end = perf_counter()
                    if n:
                        rows.append(dict(seed=seed, step=step, repeat=n, arm=arm,
                                         route_ms=1000*(routed-start), update_ms=1000*(end-routed)))
    write_rows(root/"benchmark.csv", rows)
    for arm in ("archive", "fixed", "area"):
        print(arm, "median ms per pass", *[round(np.median([r[k] for r in rows if r["arm"] == arm]), 2)
                                            for k in ("route_ms", "update_ms")])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
