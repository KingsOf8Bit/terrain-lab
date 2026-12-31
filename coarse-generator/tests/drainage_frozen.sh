#!/usr/bin/env bash
set -euo pipefail
root=${1:?fresh path under ../runs/}
mkdir "$root"
cp tests/drainage_plan.md "$root/plan.md"
grep -E '/traction/(2026|1103)/' ../runs/m13/analysis.sha256 | sha256sum -c > "$root/control.log"
uv run --no-sync pytest -q tests/test_drainage.py | tee "$root/frozen-tests.txt"
for seed in 2026 1103; do
    base=../runs/m13/traction/$seed
    dir="$root/frozen/$seed"
    mkdir -p "$dir"
    cp "$base"/{metadata.json,config.json,history.json,budget.csv,t192.png} "$dir"
    for t in 0 1 4 8 12 24 96 192; do
        uv run --no-sync python -m coarse_world.drainage "$base" --step "$t" --out "$dir/t$t.npz"
    done
done | tee "$root/frozen.log"
