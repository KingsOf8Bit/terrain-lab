#!/usr/bin/env bash
set -euo pipefail
root=${1:?run directory}
# Work on copies only. Add the same observation hook as the current solver.
cp -R ../runs/m15/source/src "$root/m15-src"
patch -d "$root/m15-src" -p3 < tests/surface_trace.patch
export PYTHONPATH="$root/m15-src"
uv run --no-sync python -c "import coarse_world; print(coarse_world.__file__)"
bash tests/surface_worlds.sh "$root" archive
