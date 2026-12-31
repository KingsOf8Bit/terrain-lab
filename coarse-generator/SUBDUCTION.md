# Gate 6 · Ocean–continent subduction

## Reproduction

Run in `coarse-generator/` with the locked environment (`uv sync --locked` on a fresh checkout).
The original extension run remains in `../runs/m5/`. Before changing the solver
I saved the following copy, including the generator and tests, and checked
the original 41 tests and paired extension report. Keep this archive intact.
The copy commands are for the original pre-change checkout only.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
mkdir -p ../runs/m6
cp -r ../runs/m5 ../runs/m6/baseline
cp -r src tests pyproject.toml uv.lock ../runs/m6/baseline/
uv run --no-sync pytest -q
uv run --no-sync python tests/review_extension.py
```

Run the following against the saved baseline to reproduce the audit, tests and
six smoke runs. The opening script uses gate 5 transport (`--raster-only` in
the CLI). Both arms of the subduction experiment use the corrected transport.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
uv run --no-sync pytest -q --tb=short
uv run --no-sync python tests/verify_runs.py
uv run --no-sync python tests/review_opening.py
for seed in 42 137 2026; do
  for mode in off on; do
    uv run --no-sync coarse-world --case tectonics --seed "$seed" --steps 24 --subduction "$mode" --out "../runs/m6/$mode/seed-$seed" || exit 1
  done
done
uv run --no-sync python tests/review_subduction.py
```

## Extension audit

[Regional comparison](../runs/m6/opening/region.png) ·
[Sections](../runs/m6/opening/section.png) ·
[Event log](../runs/m6/opening/breakup.csv)

Seed 2026, zero-based x = 280–511, z = 0–127. The comparison uses the archived
immediate gap fill and continental extension runs. The replay matched the
archived material and elevation arrays at steps 12 and 24. The map shows the
signed elevation difference and first rupture at each site. The lower right
panel records events even after the new floor moves away. `opening/regional.npz`
also records surviving samples' source and creation step in this window.

**Breakup began at step 4.** Seven sites met both thresholds in a continuing
opening. At (421, 36) prior log stretch was 0.70009 (minimum ln 2) and
thickness was 19,957 m (maximum 20,000 m). The other six were near (373, 92).
There were 367 direct breakup events through step 24. Along the plotted z = 40
line the first were x = 462–463 at step 7, then x = 330 at step 8 and x = 410
at step 15. Fresh ocean floor resets extension to zero. A low final strain
therefore cannot rule out past rupture. The corrected runs also first ruptured
at seven sites on step 4 in this region.

In the failed rift, extension stopped after two steps. Peak log stretch was
0.503 and the central column at (96, 0) retained 24.13 km of continental
crust at −1,116 m elevation at step 6. No ocean floor formed. Elevation below
sea level alone cannot diagnose breakup.

## Motion and crust accounting

The old stepped shear control on 72 × 48 produced 48 false continental
mergers and 142.6 m of peak uplift. A six-cell periodic disk now estimates
the local normal from the difference of the two plates' first spatial moments.
Moment magnitude below 45 is unresolved. At a conflict, the projection of
losing minus winning velocity onto the loser-to-winner unit normal must
exceed 0.25 cells per step. For holes the old occupant and the plate at its
back-traced source must separate faster than that threshold. This local
estimate can miss narrow slivers and very oblique convergence.

Unresolved or tangential conflicts retire sample IDs as numerical removals.
Non-opening holes resample local material with a new ID, retaining material
age plus one step. These repairs can change total thickness. Both sides of
the adjustment are measured separately. In the stepped shear test all 48
overlaps now count as numerical cleanup. Both continental and mixed controls
have zero physical removals, collision uplift, trench, belt and ocean births.

Each snapshot carries `birth_source` and `birth_step`. The latter decodes
the creation step from the sample ID. `births.npz` records every new ID with
step, source, position, plate and crust type, including short-lived samples.

| Code | Sample origin | Crust clock |
|---|---|---|
| 0 | Initial material | Seeded |
| 1 | Spreading in an oceanic opening | Reset |
| 2 | First oceanic fill over ruptured continental material | Reset |
| 3 | Numerical gap repair | Continues |
| 4 | Stretched continental material | Continues |

Only codes 1 and 2 count as new ocean. The historical immediate-fill option
(`--no-extension`) assigns code 1 to all opening births and has no rupture test.
`--raster-only` treats every gap as opening and every overlap as closing.
It cannot be combined with subduction.

The transport resolver always keeps the continental arrival at a mixed
overlap. With subduction enabled, a physically closing oceanic loser goes
down under that continent. With it disabled, the same ID leaves the grid as
unsupported convergence. Ocean–ocean convergence remains unsupported.
This keeps the material trajectories identical while changing the physical
classification and relief. Prescribed motion has no feedback from relief.

- Removed IDs equal collision plus subducted plus unsupported plus numerical
  removals. The same partition applies to summed thickness in metres at
  constant cell area. Legacy `merged_continental` and `discarded_oceanic` are
  overlapping summaries, excluded from this sum.
- Created IDs equal ocean births plus continental splits plus numerical fills.
  Splitting redistributes existing volume. Created thickness includes new
  ocean and repair material. End thickness equals start plus created minus
  removed plus collision thickness redistributed back to the grid.

## Paired runs

The 512 × 512 periodic grid, eight plates, hierarchy with five assemblies and
ten fragments, sea datum 0 m and prescribed velocities are unchanged.
Subduction defaults to off. Each active contact contributes two instantaneous
Gaussian profiles centered relative to the overlap destination along its normal.
Nearby contacts combine by maximum magnitude within three standard deviations.
The oceanic and continental masks also require the corresponding plate ID.
Widths and offsets are in cells. Positive amplitudes are in metres.

| Feature | Depth or height | Offset | Width |
|---|---|---|---|
| Oceanic trench | `--trench-depth-m 1600` | `--trench-offset 3` offshore | `--trench-width 1.5` |
| Overriding belt | `--belt-height-m 1800` | `--belt-offset 10` inland | `--belt-width 4` |

`trench_m` and `belt_m` are signed additions after regional filtering.
They lapse if contact ends. Accumulated collision `uplift_m` already
contributes via thickness. The model has no persistent volcanic deposits.

| Seed and final maps | Regional section | Subducted IDs | Collision | Other convergence | Numerical removals | Breakup | Spreading |
|---|---|---:|---:|---:|---:|---:|---:|
| [42](../runs/m6/comparison-42.png) | [42](../runs/m6/on/seed-42/section.png) | 9,598 | 18,426 | 13,559 | 721 | 869 | 35,465 |
| [137](../runs/m6/comparison-137.png) | [137](../runs/m6/on/seed-137/section.png) | 11,171 | 12,770 | 21,377 | 990 | 966 | 39,883 |
| [2026](../runs/m6/comparison-2026.png) | [2026](../runs/m6/on/seed-2026/section.png) | 9,562 | 11,125 | 21,330 | 1,047 | 784 | 36,952 |

Counts cover 24 steps with subduction enabled. [Per-step budgets](../runs/m6/budgets.csv)
include both arms. Under `../runs/m6/{off,on}/seed-{42,137,2026}/` the
start, middle and end NPZ files and elevation PNGs cover steps 0, 12 and 24
with shared ±6,000 m preview limits. Each on directory also has `change.npz`
and `section.csv`. Differences are on minus off, plotted at ±1,800 m.
Sections follow the local normal through a strong paired signal. Zero marks
the downgoing source before its last move.

`boundary_type.png` and `boundary.npz` show the final step. Type codes in
`metadata.json` refer to destination cells, with subduction given priority
at multi-way contacts. Downgoing and overriding plate, subducted ID (−1
outside events), closing speed and normals use source coordinates. Gap and
overlap counts accumulate over time. `first_breakup_step` is site based,
with zero for no event.

The 50 tests include both polarities across the cut on 80 × 80 and 96 × 55
grids. The control puts peaks 4 cells offshore and 12 inland and removes one
7 km ocean column per row per step. Translation by (+29, −11) preserves every
field and event array exactly. Budget reductions allow 1e−12 relative or
1e−7 absolute error. The review checks all 144 step budgets, initial arrays
against the archive, paired material fields, provenance, velocities and
the signed elevation response to 1e−9 m absolute tolerance.
