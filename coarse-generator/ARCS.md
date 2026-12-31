# Oceanic arcs and seed 2026 highland review

This describes the active-only control. See [M19](REMNANTS.md) for
experimental construction and the fate of inactive arcs.

The archive in `../runs/m7/baseline/` holds the two previous subduction arms,
comparisons, budgets and a pre-change code snapshot. The original `../runs/m6/`
remains in place. The new arcs-off runs match every archived array in the
subduction-on start, middle and end snapshots for all three seeds.

## Highland audit

[Contact history and trial](../runs/m7/highland/history.png) ·
[Across, along and east flank profiles](../runs/m7/highland/profiles.png)

The replay uses the original seed 2026 normal through (59, 33) and checks
the coordinates against the archived section. It extends the line across
the far flank, traces the crest north–south at x = 77, and inspects the
straight eastern edge at z = 38. Profiles use numerical elevation before
preview clipping. Each recorded contact is plotted at its destination at
that step. A separate count follows individual surviving IDs through motion.

- **Broad top.** In x = 30–120, z = 0–80, no column hit the 65 km absolute
  cap. Repeated thickening brought 2,598 columns within 1 m of the relative
  limit of 55% growth. In the crest sample (x = 66–89, z = 34–42), the median
  parcel had 12 steps with at least 100 m of thickening. Median collision
  uplift reached 3,126 m. The active ocean–continent belt adds up to 1,800 m.
  The raw peak was 6,254 m. The preview clips 92 cells at its 6,000 m upper
  limit. The white patch understates the variation.
- **Straight edge.** At (99, 38) and (100, 38) both columns are continental
  on plate 5, with zero active belt uplift. Collision uplift falls from
  2,875 m to zero. The first column thickened significantly just twice.
  The broad collision kernel reaches 22 cells in each axis. Contacts as far
  east as x = 77 within that footprint can load x = 99. As the interior fills,
  dividing by very little remaining weighted capacity concentrates shortening
  on the last eligible cells. The square footprint becomes visible even
  away from the contact. Neither a material change nor the color scale
  explains this step.
- **Single trial.** `--collision limited-support` floors the normalization
  denominator at (1,000 m)² in the structured redistribution passes.
  Capacity weights scale as squared remaining thickness times compliance.
  Only poorly supported loads are attenuated. The contact history, parcel
  IDs, masks, trench and volcanic belt were identical. The uplift jump fell
  to 75 m and the elevation jump fell from 980 to 93 m. Median crest
  elevation went from 5,724 to 5,673 m. The tradeoff is higher unretained
  shortening, tracked by `cap_loss_m`. The world sum over 24 steps rose
  from 76.38 to 110.75 million metres of column thickness at equal cell area.
  The trial stays opt-in. Both arc arms use the original structured response.

`highland/{structured,limited-support}.npz` store full numerical fields
and a local `contacts[step-1,kind,z,x-30]` history (collision then mixed
subduction). See also `across.csv`, `along.csv`, `east_flank.csv` and
`metrics.txt` in that directory.

## Ocean–ocean experiment

[Wrapped control and profiles](../runs/m7/control/profiles.png) ·
[Run summary](../runs/m7/summary.csv)

The control advances a 130-step-old oceanic plate across the x cut under
stationary 70-step-old ocean. Spreading balances the other side. For a
two-arrival oceanic overlap the resolved normal closing speed must exceed
0.25 cells/step. The plate with higher **initial mean oceanic age** goes
down. An exact tie sends the higher plate ID down. Plates initially lacking
ocean use age zero. This plate-wide proxy is fixed for the run. It prevents
local age changes and alternating ID priority from reversing polarity.
Multiway all-ocean convergence stays unsupported. Mixed contacts retain
the existing continental priority. Tangential raster conflicts stay numerical.

The old ocean ID leaves the grid once. `ocean_ocean` and
`ocean_ocean_thickness_m` are subsets of `subducted` and
`subducted_thickness_m`. Each control step removes and creates 80 samples,
with 560,000 m of column thickness in each direction. Over six steps 480
oceanic IDs go down. Zero collision or cleanup losses occur.

The shared trench lies three cells toward the downgoing side. Volcanic
centres lie ten cells along the opposite normal, with a Gaussian width of
2.4 cells. The control verifies a 13-cell separation. An independent
seed stream, periodic Gaussian filter of width four cells, and fixed site
IDs give spatially correlated supply along contacts. For standardized
signal S, amplitude is 5,600 m times clip(0.38 + 0.38 S, 0, 1). Each cell
takes the strongest local contribution within three widths on the overriding
oceanic plate. Activity follows current contacts and leaves no persistent
deposit. It is independent of water depth. The control crest ranges from
−3,353 to +949 m with three separate emergent stretches.

| Global maps | Zoom and section | Oceanic IDs subducted over 24 steps | Final active pairs | Cells raised above sea level | Raised cells still submerged |
|---|---|---:|---:|---:|---:|
| [42](../runs/m7/comparison-42.png) | [42](../runs/m7/on/seed-42/section.png) | 14,026 | 458 | 214 | 4,069 |
| [137](../runs/m7/comparison-137.png) | [137](../runs/m7/on/seed-137/section.png) | 17,649 | 430 | 462 | 5,001 |
| [2026](../runs/m7/comparison-2026.png) | [2026](../runs/m7/on/seed-2026/section.png) | 22,190 | 698 | 302 | 7,006 |

Both arms use the 512 × 512 grid, identical starting fields, hierarchy,
plate velocities, sea datum, 24 steps and ocean–continent subduction.
Turning on the deterministic oceanic polarity changes which parcels
survive. The global signed difference includes subsequent transport and
trench changes. The fourth panel isolates `arc_m`. Emergence counts cells
whose final elevation crosses zero when adding just that term.

Under `../runs/m7/{off,on}/seed-{42,137,2026}/`, the snapshot NPZ files
contain separate arc, trench, belt and collision terms. The maps share
±6,000 m limits. `boundary_type.png` shows oceanic convergence in green
(code 7). In `boundary.npz`, `ocean_ocean_sources` selects the downgoing
IDs, plates and normals at source coordinates. Each on directory includes
`change.npz`, `section.csv` and a wrapped zoom through a strong final
trench and arc pair. The section origin marks the overlap destination.

## Commands and verification

Run from `coarse-generator/` with the locked environment. The archive was
copied once before editing, when all 50 existing tests passed.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
mkdir -p ../runs/m7/baseline
cp -r ../runs/m6/{on,off,comparison-*.png,budgets.csv} src tests pyproject.toml uv.lock ../runs/m7/baseline/
uv run --no-sync pytest -q
```

For repeat runs keep that archive intact and run the following.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
uv run --no-sync pytest -q --tb=short
mkdir -p ../runs/m7/highland
uv run --no-sync python tests/review_highland.py > ../runs/m7/highland/metrics.txt
uv run --no-sync coarse-world --case ocean-arc --seed 42 --nx 128 --nz 80 --steps 6 --out ../runs/m7/control
for seed in 42 137 2026; do
  for mode in off on; do
    uv run --no-sync coarse-world --case tectonics --seed "$seed" --steps 24 --subduction on --ocean-arcs "$mode" --out "../runs/m7/$mode/seed-$seed" || exit 1
  done
done
uv run --no-sync python tests/review_arcs.py
git diff --check
```

All 58 tests passed. The arc tests reverse direction and translate the whole
control (+31, −17) on 96 × 96 and 128 × 80 grids. All fields, elevation
and trace arrays matched exactly over six steps. Reduced budgets allow
1e−7 absolute or 1e−12 relative error. The review checks 144 paired world
steps plus six control steps, including the birth ledger, thickness balance,
polarity, and removal of the final downgoing IDs.
