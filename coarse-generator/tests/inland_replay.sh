#!/usr/bin/env bash
# Run from coarse-generator, with a new directory in ../runs.
set -euo pipefail
root=${1:?supply a new run directory}
mkdir "$root"
for note in plan followup selection; do cp "tests/inland_$note.md" "$root/$note.md"; done
uv run --locked pytest -q --tb=short | tee "$root/tests.log"
bash tests/inland_smoke.sh "$root" > "$root/smoke.log" 2>&1
bash tests/inland_run.sh "$root" control 355 9319 2026
uv run --locked python tests/inland_probe.py "$root" 355 9319 2026
for arm in basement regional platform; do
    bash tests/inland_run.sh "$root" "$arm" 355 9319
done
for seed in 355 9319; do
    uv run --locked python tests/inland_review.py "$root" "$seed" control basement regional platform
    uv run --locked python tests/inland_views.py "$root" "$seed" control basement regional platform
done
bash tests/inland_run.sh "$root" platform 2026
uv run --locked python tests/inland_review.py "$root" 2026 control platform
uv run --locked python tests/inland_views.py "$root" 2026 control platform
uv run --locked python tests/inland_summary.py "$root" 355 9319 2026
uv run --locked python tests/inland_checks.py "$root"
uv run --locked python tests/inland_screen.py "$root"
