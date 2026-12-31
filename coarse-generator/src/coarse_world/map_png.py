"""Render one raw checkpoint without running the solver."""
import argparse
import json
from pathlib import Path

import numpy as np

from .render import clean_map


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("--step", type=int)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cut-x", type=int, default=0)
    p.add_argument("--cut-z", type=int, default=0)
    args = p.parse_args()
    meta = json.loads((args.run/"metadata.json").read_text())
    t = args.step if args.step is not None else meta["steps"]
    with np.load(args.run/f"t{t}.npz") as w:
        clean_map(w["elevation_m"], meta["sea_level_m"], args.out,
                  cut_x=args.cut_x, cut_z=args.cut_z)


if __name__ == "__main__":
    main()
