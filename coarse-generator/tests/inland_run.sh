#!/usr/bin/env bash
set -euo pipefail
root=$1
arm=$2
shift 2
case "$arm" in
    control) flags=() ;;
    basement) flags=(--basement) ;;
    regional) flags=(--basement regional) ;;
    platform) flags=(--basement platform) ;;
    *) exit 2 ;;
esac
mkdir -p "$root/$arm"
pids=()
for seed in "$@"; do
    out="$root/$arm/$seed"
    test ! -e "$out"
    (set -x; uv run --locked python -m coarse_world.review --seed "$seed" --traction \
       --blocks --weighted-plates --drainage --surface --suspended --creep \
       --facets --channel-cells 50 --valley-width --massifs 0.5 --arc-build-time 6 \
       --setback --arc-centres 0.16 "${flags[@]}" --out "$out") > "$out.log" 2>&1 &
    pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
