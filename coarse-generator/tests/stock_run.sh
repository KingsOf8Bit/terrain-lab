# From coarse-generator, run "bash tests/stock_run.sh ../runs/m11-repeat".
# A new output folder preserves the original interrupted run and the M10 reference.
set -euo pipefail
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl OPENBLAS_NUM_THREADS=1
export STOCK_ROOT="${1:?supply a fresh destination under ../runs/}"
mkdir "$STOCK_ROOT"
cp tests/stock_plan.json "$STOCK_ROOT/plan.json"
cp tests/stock_review_config.json "$STOCK_ROOT/review-config.json"
cp tests/stock_run.sh "$STOCK_ROOT/commands.sh"
sha256sum --quiet -c ../runs/m11/baseline/m10.sha256
diff -qr --exclude=__pycache__ src ../runs/m11/baseline/src
uv run --no-sync python tests/sweep_fixture.py "$STOCK_ROOT/fixture" > "$STOCK_ROOT/fixture.log"
for seed in 2026 137 61; do
    uv run --no-sync python tests/stock_replay.py "$seed" | tee "$STOCK_ROOT/$seed.log"
done
uv run --no-sync python tests/stock_atlas.py
# Independent reproducibility check performed on resuming M11.
mkdir "$STOCK_ROOT/recheck"
cp tests/stock_plan.json "$STOCK_ROOT/recheck/plan.json"
uv run --no-sync python tests/stock_replay.py 2026 --out "$STOCK_ROOT/recheck" > "$STOCK_ROOT/recheck/2026.log"
for ledger in flows.csv stocks.csv single.csv; do
    cmp "$STOCK_ROOT/2026/$ledger" "$STOCK_ROOT/recheck/2026/$ledger"
done
for seed in 2026 137 61; do
    uv run --no-sync python tests/stock_dry.py "$seed" | tee "$STOCK_ROOT/dry-$seed.log"
done
for pass in budget trace geometry basin review; do
    uv run --no-sync python "tests/stock_$pass.py"
done
uv run --no-sync pytest -q --tb=short | tee "$STOCK_ROOT/tests.txt"
uv run --no-sync coarse-world --case tectonics --seed 2026 --nx 128 --nz 96 --steps 24 --epochs --subduction on --ocean-arcs on --ocean-target --out "$STOCK_ROOT/smoke" > "$STOCK_ROOT/smoke.log"
sha256sum --quiet -c ../runs/m11/baseline/m10.sha256
git diff --check
