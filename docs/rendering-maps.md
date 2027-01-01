# Render a coarse world

Run from `coarse-generator/` with uv. This makes a clean 512 × 512 map
using the M20 review preset and the experimental M21 platform basement.

```bash
seed=2026
out="../runs/world-$seed"
uv run --locked python -m coarse_world.review --seed "$seed" --traction \
  --blocks --weighted-plates \
  --drainage --surface --suspended --creep \
  --facets --channel-cells 50 --valley-width --massifs 0.5 \
  --arc-build-time 6 --setback --arc-centres 0.16 \
  --basement platform \
  --out "$out"
```

Open **`../runs/world-2026/t192.png`**. The same directory holds
`config.json`, material ledgers and numerical checkpoints at steps 0, 1,
4, 8, 12, 24, 96 and 192 (`t0.npz` through `t192.npz`). Change `seed`
for another world. Choose a fresh `out` for each run.

- **M20 control** — Remove the `--basement platform` line and change `out`.
  The other M21 experiments use `--basement local` or `--basement regional`.
- **Defaults** — Traction is on. Block crust, weighted plates, the mild
  surface and drainage settings, persistent arcs and all M20–M21 experiments
  are opt-in. Passive margins and shelf settling stay off here.
- **Arc experiments** — Six-step construction requires `--surface`.
  Setback moves the trench and front together. Centres concentrate
  volcanic construction on receptive crust.

## Render a different wrap cut without replay

```bash
run=../runs/world-2026
uv run --locked python -m coarse_world.map_png "$run" \
  --step 96 --cut-x 128 --cut-z -64 --out "$run/t96-cut.png"
```

Use your saved run folder. The new top-left cell is (x = 128, z = −64)
with periodic indexing. Omit `--step` for the final map.
