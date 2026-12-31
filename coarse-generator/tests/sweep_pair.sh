#!/bin/bash
set -eu
root=${2:-../runs/m10}
PYTHONPATH="$root/baseline/src" uv run --no-sync python tests/sweep_world.py before "$1" --root "$root" "${@:3}" &
pid=$!
uv run --no-sync python tests/sweep_world.py after "$1" --root "$root" "${@:3}"
wait "$pid"
