#!/usr/bin/env bash
# From coarse-generator/ with the M16 archive available.
set -euo pipefail
root=${1:?supply a fresh directory under ../runs}
mkdir "$root"
cp tests/belts_plan.md "$root/plan.md"
grep -E '/fixed/(2026|1103)/' ../runs/m16/analysis.sha256 | sha256sum -c > "$root/m16-check.log"
uv run --no-sync pytest -q --tb=short | tee "$root/tests.log"

pair() {
    local arm=$1 seed pid
    shift
    local -a pids=()
    mkdir "$root/$arm"
    for seed in 2026 1103; do
        (set -x; uv run --no-sync python -m coarse_world.review --seed "$seed" --traction \
            --drainage --surface --suspended --creep "$@" --out "$root/$arm/$seed") \
            > "$root/$arm/$seed.log" 2>&1 &
        pids+=($!)
    done
    for pid in "${pids[@]}"; do wait "$pid"; done
}

pair control
pair belts --massifs
pair facets --facets
pair channels --facets --channel-cells 50
pair combined --facets --channel-cells 50 --massifs
pair width --valley-width
pair valley --facets --channel-cells 50 --valley-width
pair full --facets --channel-cells 50 --valley-width --massifs
pair simple --valley-width --massifs
pair mild --facets --channel-cells 50 --valley-width --massifs 0.5

uv run --no-sync python tests/belts_review.py "$root" | tee "$root/analysis.log"
uv run --no-sync python tests/belts_benchmark.py "$root" | tee "$root/benchmark.log"
uv run --no-sync python -m coarse_world.review --seed 2026 --traction --nx 128 --nz 96 --steps 24 \
    --drainage --surface --suspended --creep --facets --channel-cells 50 --valley-width --massifs \
    --out "$root/smoke" | tee "$root/smoke.log"
uv run --no-sync python -m coarse_world.map_png "$root/smoke" --step 24 --out "$root/smoke/check.png"
cmp "$root/smoke/t24.png" "$root/smoke/check.png"
