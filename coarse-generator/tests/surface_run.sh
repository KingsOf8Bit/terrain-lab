#!/usr/bin/env bash
# Run in coarse-generator/ with the locked environment and saved M15 archive.
set -euo pipefail
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
root=${1:?fresh directory under ../runs/}
mkdir "$root"
cp tests/surface_plan.md "$root/plan.md"
while read -r hash file; do
    if [[ ! -f $file && $file =~ /suspended/([0-9]+)/t192.png$ ]]; then
        file="${file%/*}/t192_seed=${BASH_REMATCH[1]}.png"
    fi
    printf '%s  %s\n' "$hash" "$file"
done < ../runs/m15/analysis.sha256 | sha256sum -c > "$root/verified.log"
uv run --no-sync pytest -q --tb=short | tee "$root/tests.log"
uv run --no-sync python -m coarse_world.review --traction --seed 2026 --surface --suspended --creep --drainage --nx 128 --nz 96 --steps 24 --out "$root/smoke" | tee "$root/smoke.log"
uv run --no-sync python -m coarse_world.map_png "$root/smoke" --step 24 --out "$root/smoke-render.png"
cmp "$root/smoke/t24.png" "$root/smoke-render.png"
file "$root/smoke-render.png" > "$root/render-check.log"
bash tests/surface_replay.sh "$root"
uv run --no-sync python tests/surface_checks.py "$root"
bash tests/surface_worlds.sh "$root" fixed
bash tests/surface_worlds.sh "$root" area --area-settling
for seed in 2026 1103; do uv run --no-sync python tests/surface_seeds.py "$root" "$seed"; done
uv run --no-sync python tests/surface_interval.py "$root"
uv run --no-sync python tests/surface_outlets.py "$root"
uv run --no-sync python tests/surface_review.py "$root" | tee "$root/analysis.log"
uv run --no-sync python tests/surface_benchmark.py "$root" | tee "$root/benchmark.log"
uv run --no-sync python tests/surface_audit.py "$root"
