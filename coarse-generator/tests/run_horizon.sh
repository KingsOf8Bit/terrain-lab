#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
out=../runs/m9
cp tests/horizon_plan.json "$out/plan.json"
start=$SECONDS
{
  for seed in 2026 137 61 42; do echo epochs "$seed"; done
  echo fixed 2026
  echo sustained 2026
  for seed in 42 137 61 7 311 997 4093; do echo fixed "$seed"; done
  for seed in 7 311 997 4093; do echo epochs "$seed"; done
} | timeout 720 xargs -P 3 -n 2 uv run --no-sync python -m coarse_world.horizon | tee "$out/run.log"
echo "wall_seconds=$((SECONDS-start))" | tee -a "$out/run.log"
