#!/usr/bin/env bash
set -euo pipefail
root=${1:?supply root containing verified frozen runs}
mkdir "$root/coupled" "$root/half" "$root/suspended" "$root/fine"
pids=()
for arm in coupled half suspended fine; do
    for seed in 2026 1103; do
        steps=1
        flags=()
        if [[ $arm == suspended || $arm == fine ]]; then flags=(--suspended); fi
        if [[ $arm == half || $arm == fine ]]; then
            if [[ $seed == 1103 ]]; then continue; fi
            steps=2
        fi
        uv run --no-sync python -m coarse_world.review --traction --seed "$seed" --surface "${flags[@]}" --drainage --surface-substeps "$steps" --out "$root/$arm/$seed" > "$root/$arm/$seed.log" 2>&1 &
        pids+=($!)
    done
done
for pid in "${pids[@]}"; do wait "$pid"; done
mkdir "$root/creep" "$root/short"
pids=()
for pair in creep/2026 creep/1103 short/2026; do
    steps=1
    if [[ $pair == short/* ]]; then steps=2; fi
    uv run --no-sync python -m coarse_world.review --traction --seed "${pair#*/}" --surface --suspended --creep --drainage --surface-substeps "$steps" --out "$root/$pair" > "$root/$pair.log" 2>&1 &
    pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
