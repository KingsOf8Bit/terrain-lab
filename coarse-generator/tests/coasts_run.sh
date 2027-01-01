#!/usr/bin/env bash
set -euo pipefail
root=$1
arm=$2
shift 2
case $arm in
    baseline) flags=() ;;
    front) flags=(--curved-fronts) ;;
    islands) flags=(--curved-fronts --arc-centres) ;;
    shelf) flags=(--shelf-settling) ;;
    setback) flags=(--setback) ;;
    centres) flags=(--setback --arc-centres 0.16) ;;
    combined) flags=(--setback --arc-centres 0.16 --shelf-settling) ;;
    *) exit 2 ;;
esac
mkdir -p "$root/$arm"
pids=()
for seed in "$@"; do
    path="$root/$arm/$seed"
    test ! -e "$path"
    (set -x; uv run --locked python -m coarse_world.review --seed "$seed" --traction \
       --blocks --weighted-plates --drainage --surface --suspended --creep \
       --facets --channel-cells 50 --valley-width --massifs 0.5 --arc-build-time 6 \
       "${flags[@]}" --out "$path") > "$path.log" 2>&1 &
    pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
