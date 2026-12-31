#!/usr/bin/env bash
# Run from coarse-generator/. Refuse to overwrite any previous comparison.
set -euo pipefail
root=${1:?supply a fresh directory under ../runs}
mkdir "$root"
cp tests/geography_plan.md "$root/plan.md"
if test -f ../runs/m17/analysis.sha256; then
    grep -E '/mild/(2026|1103)/' ../runs/m17/analysis.sha256 | sha256sum -c > "$root/m17.log"
fi

arms=(original blocks plates both)
generate() {
    local arm pid
    local -a pids=()
    for arm in "${arms[@]}"; do
        bash tests/geography_run.sh "$root" "$arm" "$@" &
        pids+=($!)
    done
    for pid in "${pids[@]}"; do wait "$pid"; done
}
review() {
    uv run --locked python tests/geography_review.py "$root" "$1" "${arms[@]}" | tee "$root/analysis-$1.log"
    uv run --locked python tests/geography_views.py "$root" "$1" 2>&1 | tee "$root/views-$1.log"
}

generate 2026 1103
for seed in 2026 1103; do
    if test -d "../runs/m17/mild/$seed"; then
        for name in t{0,1,4,8,12,24,96,192}.npz t192.png budget.csv; do
            cmp "../runs/m17/mild/$seed/$name" "$root/original/$seed/$name"
            echo "$seed/$name identical" >> "$root/replay.log"
        done
    fi
    review "$seed"
done
cp tests/geography_selection.md "$root/selection.md"
generate 7351
review 7351

uv run --locked pytest -q --tb=short 2>&1 | tee "$root/tests.log"
(
    set -x
    uv run --locked python -m coarse_world.review --seed 2026 --nx 128 --nz 96 --steps 24 \
        --traction --drainage --surface --suspended --creep --facets --channel-cells 50 \
        --valley-width --massifs 0.5 --blocks --weighted-plates --out "$root/smoke"
    uv run --locked python -m coarse_world.map_png "$root/smoke" --out "$root/smoke/check.png"
    cmp "$root/smoke/t24.png" "$root/smoke/check.png"
) > "$root/smoke.log" 2>&1
