#!/usr/bin/env bash
# Run a matched pair from coarse-generator/.
set -euo pipefail
root=$1
arm=$2
case $arm in
    control) flags=() ;;
    tau*) flags=(--arc-build-time "${arm#tau}") ;;
    *) exit 2 ;;
esac
mkdir -p "$root/$arm"
pids=()
for seed in 1103 2026; do
    path="$root/$arm/$seed"
    test ! -e "$path"
    (set -x; uv run --locked python -m coarse_world.review --seed "$seed" --traction \
      --blocks --weighted-plates \
      --drainage --surface --suspended --creep \
      --facets --channel-cells 50 --valley-width --massifs 0.5 \
      "${flags[@]}" --out "$path") > "$path.log" 2>&1 &
    pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
