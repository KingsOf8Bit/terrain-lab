#!/usr/bin/env bash
set -euo pipefail
out=$1
test ! -e "$out"
uv run --locked python -m coarse_world.review --seed 2026 --nx 96 --nz 64 --steps 12 \
  --blocks --weighted-plates --basement platform --surface --drainage --suspended --creep \
  --facets --channel-cells 50 --valley-width --massifs 0.5 --arc-build-time 6 --setback \
  --arc-centres 0.16 --mainland-arcs --bank-spread --folds --subsidence --platform-trap --out "$out"
uv run --locked python -m coarse_world.map_png "$out" --cut-x 21 --cut-z -13 --out "$out/cut.png"
