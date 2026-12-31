#!/usr/bin/env bash
# From coarse-generator/. Use a fresh folder per arm and seed.
set -euo pipefail
root=$1
arm=$2
shift 2
case $arm in
    original) flags=() ;;
    blocks) flags=(--blocks) ;;
    plates) flags=(--weighted-plates) ;;
    both) flags=(--blocks --weighted-plates) ;;
    *) exit 2 ;;
esac
mkdir -p "$root/$arm"
pids=()
for seed in "$@"; do
    path="$root/$arm/$seed"
    test ! -e "$path"
    (set -x; uv run --locked python -m coarse_world.review --seed "$seed" --traction \
      --drainage --surface --suspended --creep --facets --channel-cells 50 \
      --valley-width --massifs 0.5 "${flags[@]}" --out "$path") > "$path.log" 2>&1 &
    pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
