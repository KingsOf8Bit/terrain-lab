#!/usr/bin/env bash
# Replay with a fresh destination. Use the saved commands in each arm's log
# for an individual world. Reuse the same checkpoints for every analysis.
set -euo pipefail
root=$1
test ! -e "$root"
mkdir -p "$root"
export OPENBLAS_NUM_THREADS=1
cp tests/province_plan.md "$root/plan.md"
uv run --locked pytest -q --tb=short > "$root/tests.log"
bash tests/province_smoke.sh "$root/smoke" > "$root/smoke.log"
uv run --locked python tests/province_cases.py "$root" > "$root/cases.log"
uv run --locked python tests/province_load.py "$root"
uv run --locked python tests/province_views.py "$root"

review_arms() {
    local seed=$1 arm
    shift
    for arm in "$@"; do
        bash tests/province_run.sh "$root" "$arm" "$seed"
    done
    uv run --locked python tests/province_review.py "$root" "$seed" "$@"
}

for seed in 355 9319 2026; do
    review_arms "$seed" platform control
done
review_arms 355 fabric
review_arms 2026 settling sag trap graded mainland spread
cp tests/province_selection.md "$root/selection.md"
for seed in 355 9319; do
    review_arms "$seed" trap lead
done
review_arms 2026 lead
review_arms 4817 platform lead
uv run --locked python tests/province_atlas.py "$root"
uv run --locked python -m coarse_world.map_png "$root/platform/2026" \
  --step 96 --cut-x 128 --cut-z -64 --out "$root/t96-cut.png"
bash tests/province_run.sh "$root" fine 2026
uv run --locked python tests/province_resolution.py "$root"
uv run --locked python tests/province_verify.py "$root"
