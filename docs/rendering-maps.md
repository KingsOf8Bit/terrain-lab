# Render a terrain map

Start each block in `terrain-lab/`. Install uv and use the project's Python 3.14 environment. Initial setup needs access to the locked packages.

```bash
cd coarse-generator
uv sync --locked
```

## Generate and render a new world

Use the **traction** configuration selected for M13 map review. Choose a fresh output directory for each simulation. The command refuses to overwrite a run.

```bash
cd coarse-generator
uv run --no-sync python -m coarse_world.review --seed 2042 --traction --out ../runs/world-2042
```

This writes `t192.png`, numerical checkpoints `t0.npz`, `t1.npz`, `t4.npz`, `t8.npz`, `t12.npz`, `t24.npz`, `t96.npz` and `t192.npz`, plus `metadata.json`, `config.json`, `history.json` and `budget.csv`. Change both occurrences of 2042 for a different seed and folder.

The default grid is 512 × 512 with 2,609.0625 blocks per cell. Each axis wraps. The review runner sets one datum from the initial unexpanded reference world's 70th percentile, then uses it for the entire expanded world. The final land fraction varies. The numerical source is `elevation_m` in metres, indexed by z then x.

## Render an existing review checkpoint

The renderer reads the run's `metadata.json` and one NPZ. It needs no tectonic replay. These examples use the saved M13 run. Substitute `../runs/world-2042` for the input directory to use the example above.

```bash
cd coarse-generator
uv run --no-sync python -m coarse_world.map_png ../runs/m13/traction/2026 --step 192 --out ../runs/m13/check-2026.png
uv run --no-sync python -m coarse_world.map_png ../runs/m13/traction/2026 --step 96 --cut-x 256 --cut-z 128 --out ../runs/m13/check-2026-t96-shifted.png
```

Omitting `--step` selects the final checkpoint. Use a saved step. The default top-left cell is x=0, z=0. The two cut options change which cell appears there. They wrap pixels without changing any data. Each output is a single RGB terrain image at native resolution. Water and land use a common palette from 6,000 m below to 6,000 m above the fixed datum. More extreme heights saturate only in the PNG.

**Simulation settings** include `--seed`, `--steps`, `--nx`, `--nz`, `--traction` and the experimental process flags on `review`. Width and height change extent at equal spacing. The review runner defaults to `--traction` for sustained pulls when evaluating plate damage. Use `--no-traction` only to replay the instantaneous motion trial. The standard `coarse-world` defaults remain separate.

**Rendering settings** on `map_png` select the checkpoint, cut and PNG path only. A new PNG replaces an existing file at that path. Older experiments with different metadata or checkpoint names need their own datum and field selection.

## Small rectangular smoke test

```bash
cd coarse-generator
uv run --no-sync python -m coarse_world.review --seed 2026 --traction --nx 128 --nz 96 --steps 24 --out ../runs/review-smoke
uv run --no-sync python -m coarse_world.map_png ../runs/review-smoke --step 24 --out ../runs/review-smoke/check.png
cmp ../runs/review-smoke/t24.png ../runs/review-smoke/check.png
```

Both files should be 128 × 96. A successful comparison prints nothing.
