#!/usr/bin/env bash
set -euo pipefail
root=${1:?run directory}
arm=${2:?variant}
shift 2
mkdir "$root/$arm"
pids=()
for pair in 2026 1103 half; do
    seed=$pair
    n=1
    if [[ $pair == half ]]; then seed=2026; n=2; fi
    uv run --no-sync python tests/surface_trace.py --traction --seed "$seed" --surface --suspended --creep --drainage --surface-substeps "$n" "$@" --out "$root/$arm/$pair" > "$root/$arm/$pair.log" 2>&1 &
    pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
