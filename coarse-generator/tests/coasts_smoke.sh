#!/usr/bin/env bash
set -euxo pipefail
out=$1/smoke
uv run --locked python -m coarse_world.review --seed 2026 --nx 128 --nz 96 --steps 8 \
  --traction --blocks --weighted-plates --drainage --surface --suspended --creep \
  --facets --channel-cells 50 --valley-width --massifs 0.5 --arc-build-time 6 \
  --setback --arc-centres 0.16 --shelf-settling --out "$out"
uv run --locked python -m coarse_world.map_png "$out" --cut-x 37 --cut-z -12 --out "$out/cut.png"
uv run --locked python - "$out" <<'PY'
from pathlib import Path
import sys
import numpy as np
from PIL import Image

p = Path(sys.argv[1])
rgb = np.asarray(Image.open(p/"t8.png"))
assert rgb.shape == (96,128,3)
np.testing.assert_array_equal(np.roll(rgb,(12,-37),(0,1)),np.asarray(Image.open(p/"cut.png")))
PY
