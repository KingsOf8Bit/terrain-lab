"""Serial timings on identical final M16 beds. Rotate order after warm-up."""
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from coarse_world import drainage, fluvial
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows


def main(root):
    rows = []
    arms = ["control", "facets", "channels", "width", "valley"]
    for seed in ("2026", "1103"):
        cfg = {arm: json.loads((root/arm/seed/"config.json").read_text()) for arm in arms}
        level = cfg["control"]["datum"]
        with np.load(root/"control"/seed/"t192.npz") as data:
            h, sites, province = data["elevation_m"], data["seeds"], data["seed_province"]
        for rep in range(len(arms)+1):
            for arm in arms[rep:]+arms[:rep]:
                p = fluvial.Parameters(**cfg[arm]["surface_model"])
                start = perf_counter()
                d = drainage.route(h, level, sites, facets=p.facets, channel_cells=p.channel_cells)
                routed = perf_counter()
                fluvial.evolve(Grid(), h, level, d, province, 1., p)
                end = perf_counter()
                if rep:
                    rows.append(dict(seed=seed, arm=arm, repeat=rep,
                                     route_ms=1000*(routed-start), update_ms=1000*(end-routed)))
    write_rows(root/"benchmark.csv", rows)
    for arm in arms:
        print(arm, "median routing and update ms",
              *[round(np.median([r[k] for r in rows if r["arm"] == arm]), 2)
                for k in ("route_ms", "update_ms")])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
