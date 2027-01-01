# Render a coarse world

Run these Bash commands from `coarse-generator/`. Choose a fresh root under
`../runs/` for each replay. Generation creates its own destination directory.
If your home cache is read-only, first run
`export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl`.

## M21 platform comparison and M22 review

```bash
seed=2026
root=../runs/map-review
common=(--seed "$seed" --traction --blocks --weighted-plates
        --drainage --surface --suspended --creep
        --facets --channel-cells 50 --valley-width --massifs 0.5
        --arc-build-time 6 --setback --arc-centres 0.16)
uv run --locked python -m coarse_world.review "${common[@]}" \
  --basement platform --out "$root/platform/$seed"
uv run --locked python -m coarse_world.review "${common[@]}" \
  --basement platform --mainland-arcs --bank-spread --out "$root/lead/$seed"
```

Open **`../runs/map-review/platform/2026/t192.png`** and
**`../runs/map-review/lead/2026/t192.png`**. Each clean PNG shows one
period of signed terrain at native resolution. Use `elevation_m` in the NPZ
and subtract `datum` in `config.json` for signed heights. `depth_m` measures
distance below datum, while `marine` records connected sea. The 192-step
runs save t0, t1, t4, t8, t12, t24, t96 and t192 NPZs. Each directory
also contains `metadata.json`, `history.json`, `budget.csv`, `surface.csv`
and `volcanism.csv`.

To isolate inherited basement, keep the same shell variables and run M20.

```bash
uv run --locked python -m coarse_world.review "${common[@]}" --out "$root/control/$seed"
```

Traction defaults on. These review treatments are opt-in. M20 setback moves
the front and trench together. Arc centres focus oceanic construction on
receptive rock. Six-step construction requires the surface solver. Other M21
experiments use `--basement local` or `--basement regional`.

| Additional M22 flags | Effect with the M21 options above |
|---|---|
| `--mainland-arcs` | Use the active overriding continental belt and inherited pathways to feed finite volcanic centres. Requires `--arc-centres` and persistent construction. |
| `--bank-spread` | Share steep oceanic construction targets across faces within one plate. Requires `--arc-build-time`. |
| `--folds` | Carry layer phase and shortening direction. Exposed beds modify incision. Requires `--surface`. |
| `--subsidence` | Allow delayed downward deflection near high loads and thin margins. Requires `--surface`. |
| `--platform-trap` or `--platform-trap graded` | Requires `--subsidence`. Reserve 85 m of water or vary the reserve with deflection (`graded`). Capture some remaining river plume on low margins. Compare separately with M20 `--shelf-settling`. |

To run isolated trials use `bash tests/province_run.sh "$root" trap "$seed"`
or replace `trap` with `sag`, `graded`, `settling`, `fabric`, `spread` or `mainland`.
These write to `$root/<arm>/$seed/` with the command in the adjacent log.
Controlled motion and mantle experiments stay in the test harness. For example,
`uv run --locked python tests/province_cases.py "$root" drift hotspot plateau`
writes to `$root/cases/`. See [the M22 review](../coarse-generator/PROVINCES.md).

## Fixed extent for seed 2026

Use the M21 run above as the reference. Keep the same shell variables.

```bash
uv run --locked python -m coarse_world.review "${common[@]}" --basement platform \
  --nx 768 --nz 768 --fixed-extent \
  --motion-history "$root/platform/$seed/history.json" --out "$root/fine/$seed"
uv run --locked python tests/province_resolution.py "$root"
```

Open `$root/fine/2026/t192.png` and `$root/resolution/alignments.png`.
The analysis script specifically compares 2026. It checks all phases of
4×4 and 6×6 periodic means on a common 128² grid.

- Normally `--nx` and `--nz` change extent at 2609.0625 blocks per cell.
  `--fixed-extent` instead holds x at 1,335,840 blocks. Both axes use that
  width divided by nx, or 1739.375 at 768. Height follows nz at equal
  pitch. Use nx ≥ 512 and integral reference height 512 × nz / nx.
- The finer run resamples the 512-wide initial columns and forcing, scales
  process widths and evolves its own fields. Without a motion history it
  computes new plate responses. `--motion-history` prescribes a matching
  seed's split-free reference translations. It rounds cumulative paths
  and uses the reference commands to classify conflicts. The discrete
  contacts, erosion and coastlines can diverge. See the review for limits.

## Change the wrap cut from a saved numerical checkpoint

```bash
run=../runs/map-review/platform/2026
uv run --locked python -m coarse_world.map_png "$run" \
  --step 96 --cut-x 128 --cut-z -64 --out "$run/t96-cut.png"
```

The new top-left cell is (x = 128, z = −64) with periodic indexing. Omit
`--step` for the final map. This reads the checkpoint without replay.
