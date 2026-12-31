#!/usr/bin/env bash
# From coarse-generator/. Compare identical 24-step histories of initial conditions.
set -eu
export OPENBLAS_NUM_THREADS=1
mkdir -p ../runs/m8
echo '42 137 2026 7 61 311 997 4093' > ../runs/m8/seeds.txt
for mode in fixed epochs; do
  args=()
  if [[ "$mode" == epochs ]]; then args+=(--epochs); fi
  tr ' ' '\n' < ../runs/m8/seeds.txt | xargs -P 3 -I{} uv run --no-sync coarse-world \
    --case tectonics --seed {} --steps 24 --subduction on --ocean-arcs on "${args[@]}" \
    --out "../runs/m8/$mode/seed-{}"
done
