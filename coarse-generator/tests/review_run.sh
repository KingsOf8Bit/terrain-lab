# From coarse-generator/ after uv sync --locked
set -euo pipefail
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
export ROOT=${1:?supply a fresh directory under ../runs/}
mkdir "$ROOT"
cp ../runs/m13/{plan.md,selection.json,recommendation.json} "$ROOT/"
sha256sum --quiet -c ../runs/m12/analysis.sha256 > "$ROOT/baseline-check.log"
uv run --no-sync pytest -q --tb=short | tee "$ROOT/tests.txt"
uv run --no-sync python -m coarse_world.review --seed 2026 --traction --nx 128 --nz 96 --steps 24 --out "$ROOT/smoke" > "$ROOT/smoke.log"
uv run --no-sync python -m coarse_world.map_png "$ROOT/smoke" --step 24 --out "$ROOT/smoke-render.png"
cmp "$ROOT/smoke/t24.png" "$ROOT/smoke-render.png"
pilot='61 137 2026'
all="$pilot 718 1103 8441"
bash tests/review_batch.sh drag "$pilot" --drag 1 --no-traction
bash tests/review_batch.sh weak "$pilot" --drag .12 --no-traction
bash tests/review_batch.sh moderate "$all" --drag .06 --no-traction
for arm in axis capacity shapes; do
    bash tests/review_batch.sh "$arm" "$pilot" --drag .06 "--$arm" --no-traction
done
uv run --no-sync python tests/review_cases.py "$ROOT/cases" > "$ROOT/cases.log"
bash tests/review_batch.sh origin 2026 --drag 0 --offset 0 --axis --no-traction
bash tests/review_batch.sh replay 2026 --drag 0 --offset 0 --no-traction
bash tests/review_batch.sh supply 2026 --drag .06 --supply --no-traction
bash tests/review_batch.sh traction "$all" --traction
bash tests/review_batch.sh uniform "$pilot" --drag 0 --rate .74 --traction
bash tests/review_batch.sh taper 2026 --taper --no-traction
uv run --no-sync python tests/review_birth.py "$ROOT" > "$ROOT/birth.log"
uv run --no-sync python tests/review_metrics.py "$ROOT" > "$ROOT/metrics.log"
uv run --no-sync python tests/review_profiles.py "$ROOT"
uv run --no-sync python tests/review_natural.py "$ROOT"
for pair in '1103 24 32' '2026 16 24' '718 3 1' '61 19 12' '8441 31 5'; do
    uv run --no-sync python tests/review_natural.py "$ROOT" moderate $pair
done
for s in $all; do
    uv run --no-sync python tests/review_natural.py "$ROOT" traction "$s" 0 0
done
uv run --no-sync python tests/review_natural.py "$ROOT" traction 61 19 12
uv run --no-sync python -m coarse_world.map_png "$ROOT/traction/2026" --step 192 --out "$ROOT/check-2026.png"
uv run --no-sync python -m coarse_world.map_png "$ROOT/traction/2026" --step 96 --cut-x 256 --cut-z 128 --out "$ROOT/check-2026-t96-shifted.png"
cmp "$ROOT/check-2026.png" "$ROOT/clean/traction-2026-t192.png"
uv run --no-sync python tests/review_verify.py "$ROOT" | tee "$ROOT/verify.log"
