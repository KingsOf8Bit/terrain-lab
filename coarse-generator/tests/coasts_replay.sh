#!/usr/bin/env bash
# From coarse-generator. Supply a new destination under ../runs.
set -euo pipefail
root=${1:?supply a new run directory}
mkdir "$root"
for note in plan followup selection; do cp "tests/coasts_$note.md" "$root/$note.md"; done
uv run --locked pytest -q --tb=short | tee "$root/tests.log"
bash tests/coasts_smoke.sh "$root" > "$root/smoke.log" 2>&1
uv run --locked python tests/coasts_fixture.py "$root"
bash tests/coasts_run.sh "$root" baseline 1103 2026
uv run --locked python tests/coasts_probe.py "$root/baseline" > "$root/probe.log"
for s in 1103 2026; do
    if test -d "../runs/m19/tau6/$s"; then
        for file in t{0,1,4,8,12,24,96,192}.npz budget.csv t192.png volcanism.csv; do
            cmp "../runs/m19/tau6/$s/$file" "$root/baseline/$s/$file"
            echo "$s/$file identical" >> "$root/replay.log"
        done
    fi
done
for arm in front islands shelf setback centres; do
    bash tests/coasts_run.sh "$root" "$arm" 1103 2026
done
uv run --locked python tests/coasts_screen.py "$root" 1103 2026 > "$root/screen.log"
for s in 1103 2026; do
    uv run --locked python tests/coasts_review.py "$root" "$s" baseline front islands shelf setback centres > "$root/audit-$s.log"
done
bash tests/coasts_run.sh "$root" combined 1103 2026
for s in 1103 2026; do
    uv run --locked python tests/coasts_review.py "$root" "$s" combined > "$root/combined-$s.log"
done
for arm in baseline centres; do bash tests/coasts_run.sh "$root" "$arm" 7351; done
uv run --locked python tests/coasts_review.py "$root" 7351 baseline centres > "$root/audit-7351.log"
uv run --locked python tests/coasts_lines.py "$root"
uv run --locked python tests/coasts_views.py "$root" 1103 2026 7351
uv run --locked python tests/coasts_passage.py "$root"
