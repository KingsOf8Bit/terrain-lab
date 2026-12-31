# Run from coarse-generator with bash tests/load_run.sh ../runs/m12-repeat
set -euo pipefail
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl OPENBLAS_NUM_THREADS=1
export LOAD_ROOT="${1:?supply a fresh directory under ../runs/}"
mkdir "$LOAD_ROOT"
cp tests/load_plan.json "$LOAD_ROOT/plan.json"
cp tests/load_run.sh "$LOAD_ROOT/commands.sh"
sha256sum --quiet -c ../runs/m12/baseline/checksums
uv run --no-sync pytest -q --tb=short | tee "$LOAD_ROOT/tests.txt"
uv run --no-sync coarse-world --case tectonics --seed 2026 --nx 128 --nz 96 --steps 24 --epochs --turn-period 24 --subduction on --ocean-arcs on --ocean-target --underthrust --distributed-rift --evolving-supply --out "$LOAD_ROOT/smoke" > "$LOAD_ROOT/smoke.log"
uv run --no-sync python tests/sweep_fixture.py "$LOAD_ROOT/fixture" > "$LOAD_ROOT/slab.log"
uv run --no-sync python tests/load_fixture.py > "$LOAD_ROOT/fixtures.log"
run_world() {
    uv run --no-sync python tests/load_world.py "$@" > "$LOAD_ROOT/$1-$2.log"
}
run_world replay 2026 --baseline
run_world local 2026 --local
for seed in 61 137 2026; do
    run_world process "$seed"
    run_world cluster "$seed" --cluster
    run_world footprint "$seed" --offset .65
done
cp tests/load_selection.json "$LOAD_ROOT/selection.json"
for seed in 718 1103 8441; do
    run_world process "$seed"
    run_world footprint "$seed" --offset .65
done
run_world ridge 2026 --supply
run_world taper 2026 --baseline --taper
for seed in 61 137 2026; do
    run_world broad "$seed" --sigma 14
done
for stage in metrics audit water edges forks maps; do
    uv run --no-sync python "tests/load_$stage.py" > "$LOAD_ROOT/$stage.log"
done
