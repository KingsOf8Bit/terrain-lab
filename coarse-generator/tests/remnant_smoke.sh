#!/usr/bin/env bash
set -euo pipefail
out=$1/smoke
set -x
uv run --locked python -m coarse_world.review --seed 2026 --nx 128 --nz 96 --steps 24 \
    --traction --blocks --weighted-plates --drainage --surface --suspended --creep \
    --facets --channel-cells 50 --valley-width --massifs 0.5 --arc-build-time 6 --out "$out"
uv run --locked python -m coarse_world.map_png "$out" --out "$out/check.png"
cmp "$out/t24.png" "$out/check.png"
