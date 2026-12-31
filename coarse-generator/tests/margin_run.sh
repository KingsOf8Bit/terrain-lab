#!/usr/bin/env bash
# From coarse-generator/ after uv sync --locked. Requires the M13 archive.
set -euo pipefail
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
root=${1:?supply a fresh directory under ../runs/}
mkdir "$root"
cp tests/margin_plan.json "$root/plan.json"
sha256sum --quiet -c ../runs/m13/analysis.sha256 > "$root/m13-check.log"
echo verified >> "$root/m13-check.log"
uv run --no-sync pytest -q --tb=short | tee "$root/tests.txt"
uv run --no-sync python tests/margin_fixture.py "$root" --first > "$root/first-fixture.log"
uv run --no-sync python tests/margin_fixture.py "$root" > "$root/fixture.log"
uv run --no-sync python -m coarse_world.review --seed 2026 --traction --margins --passive-only --nx 128 --nz 96 --steps 24 --out "$root/smoke" > "$root/smoke.log"
uv run --no-sync python -m coarse_world.map_png "$root/smoke" --step 24 --out "$root/smoke-render.png"
cmp "$root/smoke/t24.png" "$root/smoke-render.png"
file "$root/smoke-render.png" > "$root/render-check.txt"
for arm in worlds passive; do
    mkdir "$root/$arm"
    flags=(--traction --margins)
    if [[ $arm == passive ]]; then flags+=(--passive-only); fi
    pids=()
    for seed in 61 137 2026 1103; do
        uv run --no-sync python -m coarse_world.review --seed "$seed" "${flags[@]}" --out "$root/$arm/$seed" > "$root/$arm/$seed.log" 2>&1 &
        pids+=($!)
    done
    for pid in "${pids[@]}"; do wait "$pid"; done
done
uv run --no-sync python tests/margin_worlds.py "$root" > "$root/analysis.log" 2>&1
uv run --no-sync python tests/margin_atlas.py "$root" > "$root/atlas.log" 2>&1
uv run --no-sync python tests/margin_checks.py "$root" > "$root/checks.log" 2>&1
uv run --no-sync python -m coarse_world.review --seed 137 --traction --margins --passive-only --out "$root/repeat-137" > "$root/repeat-137.log"
uv run --no-sync python - "$root" <<'PY' > "$root/repeat-check.log"
from pathlib import Path
import sys
import numpy as np

root = Path(sys.argv[1])
a,b = root/'passive/137',root/'repeat-137'
for file in sorted(a.glob('t*.npz')):
    with np.load(file) as old, np.load(b/file.name) as repeat:
        assert set(old)==set(repeat)
        for key in old:
            np.testing.assert_array_equal(old[key],repeat[key])
        print(file,len(old),'identical arrays')
for n in ['budget.csv','t192.png']:
    assert (a/n).read_bytes()==(b/n).read_bytes()
    print(n,'byte identical')
PY
