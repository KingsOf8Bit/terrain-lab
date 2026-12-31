#!/usr/bin/env bash
# From coarse-generator/. Use a fresh output directory.
set -euo pipefail
root=${1:?supply a fresh directory under ../runs}
mkdir "$root"
cp tests/remnant_plan.md "$root/plan.md"
if test -f ../runs/m18/analysis.sha256; then
    grep -E '/both/(1103|2026)/' ../runs/m18/analysis.sha256 | sha256sum -c > "$root/m18.log"
fi
for arm in control tau4 tau8 tau6; do
    if test "$arm" = tau6; then cp tests/remnant_followup.md "$root/followup.md"; fi
    bash tests/remnant_run.sh "$root" "$arm"
done
for seed in 1103 2026; do
    if test -d "../runs/m18/both/$seed"; then
        for name in t{0,1,4,8,12,24,96,192}.npz t192.png budget.csv; do
            cmp "../runs/m18/both/$seed/$name" "$root/control/$seed/$name"
            echo "$seed/$name identical" >> "$root/control-replay.log"
        done
    fi
done
uv run --locked python tests/remnant_cases.py "$root" 2>&1 | tee "$root/cases.log"
uv run --locked python tests/remnant_review.py "$root" 2>&1 | tee "$root/analysis.log"
uv run --locked python tests/remnant_views.py "$root" 2>&1 | tee "$root/views.log"
uv run --locked pytest -q --tb=short tests/test_remnants.py | tee "$root/focused.log"
uv run --locked pytest -q --tb=short | tee "$root/tests.log"
bash tests/remnant_smoke.sh "$root" > "$root/smoke.log" 2>&1
