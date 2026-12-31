set -eu
root=${ROOT:-../runs/m13}
arm=$1
seeds=$2
shift 2
mkdir -p "$root/$arm"
pids=()
for s in $seeds; do
    uv run --no-sync python -m coarse_world.review --seed "$s" --out "$root/$arm/$s" "$@" > "$root/$arm/$s.log" 2>&1 &
    pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do
    wait "$pid" || failed=1
done
for s in $seeds; do
    tail -n 1 "$root/$arm/$s.log"
    test -s "$root/$arm/$s/t192.npz"
done
exit "$failed"
