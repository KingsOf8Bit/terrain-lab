#!/bin/bash
# From coarse-generator/. Always create a fresh sibling of the preserved run.
set -euo pipefail
export SWEEP_ROOT=${1:?supply a new directory under ../runs/}
mkdir "$SWEEP_ROOT"
cp -r ../runs/m10/baseline "$SWEEP_ROOT/"
cp tests/sweep_plan.json "$SWEEP_ROOT/plan.json"
old="$SWEEP_ROOT/baseline/src"
sha256sum --quiet -c "$SWEEP_ROOT/baseline/checksums"
sed "s|../runs/m9/drift.csv|$SWEEP_ROOT/replay.csv|" tests/horizon_drift.py |
    PYTHONPATH="$old" uv run --no-sync python -
cmp ../runs/m9/drift.csv "$SWEEP_ROOT/replay.csv"
PYTHONPATH="$old" uv run --no-sync python tests/sweep_fixture.py "$SWEEP_ROOT/legacy" --legacy
uv run --no-sync pytest -q --tb=short | tee "$SWEEP_ROOT/tests.txt"
uv run --no-sync python tests/sweep_fixture.py "$SWEEP_ROOT/verified" > "$SWEEP_ROOT/verified.log"
for seed in 2026 137 61; do
    bash tests/sweep_pair.sh "$seed" "$SWEEP_ROOT" > "$SWEEP_ROOT/$seed.log"
done
uv run --no-sync python tests/sweep_coverage.py > "$SWEEP_ROOT/coverage.log"
bash tests/sweep_pair.sh 61 "$SWEEP_ROOT" --freeze-after 96 > "$SWEEP_ROOT/matched.log"
for seed in 2026 137 61; do
    uv run --no-sync python tests/sweep_world.py cluster "$seed" > "$SWEEP_ROOT/cluster-$seed.log"
done
uv run --no-sync python tests/sweep_layout.py > "$SWEEP_ROOT/layout.log"
uv run --no-sync python tests/sweep_audit.py > "$SWEEP_ROOT/audit.log"
uv run --no-sync python tests/sweep_review.py > "$SWEEP_ROOT/review.log"
uv run --no-sync python tests/sweep_volume.py
uv run --no-sync coarse-world --case tectonics --seed 2026 --nx 128 --nz 96 --steps 24 --epochs --subduction on --ocean-arcs on --ocean-target --out "$SWEEP_ROOT/smoke"
