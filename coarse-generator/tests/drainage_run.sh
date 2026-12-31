#!/usr/bin/env bash
# Run from coarse-generator/ with the locked environment and M13 controls.
set -euo pipefail
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
root=${1:?fresh path under ../runs/}
bash tests/drainage_frozen.sh "$root"
uv run --no-sync pytest -q --tb=short | tee "$root/tests.txt"
uv run --no-sync python tests/drainage_fixture.py "$root"
uv run --no-sync python -m coarse_world.review --traction --seed 2026 --surface --drainage --nx 128 --nz 96 --steps 24 --out "$root/smoke" | tee "$root/smoke.log"
uv run --no-sync python -m coarse_world.map_png "$root/smoke" --step 24 --out "$root/smoke-render.png"
cmp "$root/smoke/t24.png" "$root/smoke-render.png"
uv run --no-sync python -m coarse_world.review --traction --seed 2026 --surface --suspended --drainage --nx 128 --nz 96 --steps 24 --out "$root/second-smoke"
bash tests/drainage_worlds.sh "$root"
uv run --no-sync python tests/drainage_review.py "$root" | tee "$root/analysis.log"
uv run --no-sync python tests/drainage_regions.py "$root"
