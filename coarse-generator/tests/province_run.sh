#!/usr/bin/env bash
set -euo pipefail
root=$1 arm=$2 seed=$3
out="$root/$arm/$seed"
flags=(--basement platform)
case "$arm" in
  control) flags=() ;;
  platform) ;;
  fine) flags+=(--nx 768 --nz 768 --fixed-extent --motion-history "$root/platform/$seed/history.json") ;;
  settling) flags+=(--shelf-settling) ;;
  mainland) flags+=(--mainland-arcs) ;;
  spread) flags+=(--bank-spread) ;;
  lead) flags+=(--mainland-arcs --bank-spread) ;;
  sag) flags+=(--subsidence) ;;
  trap) flags+=(--subsidence --platform-trap) ;;
  graded) flags+=(--subsidence --platform-trap graded) ;;
  fabric) flags+=(--folds) ;;
  *) exit 2 ;;
esac
mkdir -p "$root/$arm"
test ! -e "$out"
(set -x
 uv run --locked python -m coarse_world.review --seed "$seed" --traction \
   --blocks --weighted-plates --drainage --surface --suspended --creep \
   --facets --channel-cells 50 --valley-width --massifs 0.5 --arc-build-time 6 \
   --setback --arc-centres 0.16 "${flags[@]}" --out "$out"
) > "$out.log" 2>&1
