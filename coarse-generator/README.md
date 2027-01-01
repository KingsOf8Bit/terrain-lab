# Coarse world

Start with the [map rendering guide](../docs/rendering-maps.md) and the [M22 decision memo](PROVINCES.md).
Earlier comparisons cover [M21 interiors](INLAND.md), [M20 coasts](COASTS.md),
[M19 arcs and old belts](REMNANTS.md)
and [M18 initializer comparison](GEOGRAPHY.md).

See [M16 and M17 surface experiments](DRAINAGE.md) for drainage, erosion and massif support, and the [traction review](../runs/m13/decision.md) for long-horizon motion.

See [the relative motion and coverage audit](SWEEP.md) for the current subduction update, fixed-datum comparisons and review maps.

See [the full standalone plan](PLAN.md) for the sequence and review gates.
The [long-horizon validation](HORIZON.md) includes the decision memo, review
maps and commands. [Epochs](EPOCHS.md), [arcs](ARCS.md) and [subduction](SUBDUCTION.md) describe
the baseline and crust accounting. Earlier tectonics commands use `--raster-only`
to replay their historical overlap and gap rules.

Run from `coarse-generator/` with the locked environment. On a fresh checkout
use `uv sync --locked` first. The commands below used the existing environment
with writable local caches.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
```

## Gate 1 · Periodic surface

```sh
uv run --no-sync pytest -q
uv run --no-sync coarse-world --seed 42 --out ../runs/m1
uv run --no-sync coarse-world --seed 42 --nx 384 --nz 256 --out ../runs/m1-rect
```

Each directory contains `metadata.json`, `surface.npz`, `elevation.png` and
`seams.png`. The surface is seeded noise smoothed with a periodic Fourier
filter to exercise the data path. The red margin ticks in the shifted view
locate the original joins. Inspect the center for the four original corners.

Load the NPZ with `numpy.load`. The master `elevation_m` is floating point.
The separate `depth_m` measures distance below `--sea-level` (default 0 m),
clipped to zero above it. This is a geometric depth, with no connectivity
analysis. Preview colors saturate at 6000 m either side of the datum.

All maps use one sample per cell, rows increasing down (+z) and columns
increasing right (+x). Opposite edges are adjacent. Each axis period in
blocks is its cell count times `--cell-blocks` (default 2609.0625). Change
`--nx` and `--nz` to change coverage. For 768 square at the original extent,
use `--nx 768 --nz 768 --cell-blocks 1739.375`. Use a separate output
directory per configuration. Repeating a command replaces its named outputs.

## Gate 2 · Controlled ocean-floor spreading

```sh
uv run --no-sync pytest -q
uv run --no-sync coarse-world --case spreading --seed 42 --steps 64 --out ../runs/m2
uv run --no-sync coarse-world --case spreading --seed 42 --steps 64 --nx 384 --nz 256 --out ../runs/m2-rect
```

Start with `evolution.png` and `plate_ids.png`. Each directory also contains
`metadata.json`, `start.npz`, `middle.npz`, `end.npz` and a matching
`<stage>_elevation.png` for each archive. All three use −5400 to −1600 m.
The middle step rounds down for odd durations. Use at least two steps
and four columns.

All samples are oceanic. Initial IDs are `z * nx + x`. Each NPZ adds the
following fields alongside `elevation_m` and `depth_m`.

| Field | Interpretation |
| --- | --- |
| `plate_id` | 1 moves (−1, +1) and 2 moves (+1, +1) in (x, z) cells per step |
| `crust_id` | Unique material ID retained until removal. IDs ≥ nx × nz were born during the run |
| `age_steps` | Zero at birth, then increases by one each step |
| `buoyancy_m` | Floating-point elevation offset carried unchanged by the parcel |

The ridge bends periodically around `nx // 3`. It drifts one row in +z
per step with both plates, so parcels can cross either cut or a corner.
At step t, roll the metadata array `ridge_before_x_by_row_at_start` by
+t rows. Each entry r gives the opening between x = r−1 and x = r.
One parcel forms on each side of the opening per row and step. Pale plate
colors mark these births. The opposing sink at r + floor(nx / 2), modulo
nx, removes one parcel per plate per row to balance area. It has no
collision physics.

The ridge is active before step zero. Each initial parcel's age is the
number of x cells traveled from its side of the opening. Both sides sample
the same seeded buoyancy history at birth, indexed by the drifting ridge
row and birth step, including negative steps. This avoids an age cliff at
the first simulated births and gives young floor variation along the ridge.
Paired parcels have matching properties, so the two flanks are symmetric
within a row. The source repeats every nx steps in this controlled case.
The illustrative elevation in meters is
`-4800 + 2600 * exp(-age_steps / 75) + buoyancy_m`. A step has no
calibrated geological duration. Sea level affects the depth export
independently of crust age.

## Verification

The first gate passed 6 tests before spreading was added. The suite at gate 2
passed 18. To repeat only the first gate use
`uv run --no-sync pytest -q tests/test_surface.py`. The spreading checks
follow every surviving ID, age and plate through repeated steps, account
for births and removals, and relocate the cuts together with the forcing.
The shifted arrays must match exactly after undoing the translation.
Regression tests check for flat columns, age jumps and abnormal slopes at
the boundary between initial and newly created floor, and verify that
opposing parcels meet at the same elevation at the sink on even widths.

## Gate 3 · First multi-plate world

Run these commands from `coarse-generator/` with the environment above.
The unchanged baseline passed 18 tests before implementation. The final
suite passed 28, including the controlled spreading and collision cases.

```sh
uv run --no-sync pytest -q
for seed in 42 137 2026; do
  uv run --no-sync coarse-world --case tectonics --raster-only --seed "$seed" --steps 24 --no-extension --layout legacy --collision legacy --out "../runs/m3/seed-$seed" || exit 1
done
uv run --no-sync python tests/verify_runs.py
```

The three output directories are `runs/m3/seed-42/`, `runs/m3/seed-137/`
and `runs/m3/seed-2026/` relative to the repository root. These runs use
512 × 512 square cells, the original block extent and sea level 0 m.

| Output in each directory | What to inspect |
| --- | --- |
| `evolution.png` | Steps 0, 12 and 24 side by side |
| `start_elevation.png`, `middle_elevation.png`, `end_elevation.png` | Elevation and bathymetry on one scale, −6000 to +6000 m |
| `seams.png` | Final field rolled by half of each period, with the original joins at the red ticks |
| `plate_id.png`, `crust_type.png`, `age_steps.png`, `uplift_m.png` | Three time slices per diagnostic with a shared legend |
| `start.npz`, `middle.npz`, `end.npz` | `elevation_m`, `depth_m`, `plate_id`, `crust_id`, `crust_type`, `age_steps`, `thickness_m` and `uplift_m` |
| `metadata.json` | Geometry, seed, snapshot times, prescribed (x, z) velocities indexed by plate ID, and per-step budgets |

### Model and limits

Eight separated sites define a periodic Voronoi partition in gently warped
coordinates. The sites are used only for initialization. Independent seed
streams produce motion and crust fields. A broad periodic field determines
crust type (0 oceanic, 1 continental). Continental thickness varies with
core and relief fields. Initial ocean ages decrease near predicted openings
so the first births meet young floor. Each plate gets one of the eight
nonzero integer directions with components between −1 and +1 cells per
step. These are fixed for the run. Steps have no geological time calibration.

Each step routes every parcel to its wrapped destination, carrying ID,
ownership, type, thickness and accumulated uplift, and incrementing age.
The controlled ridge and this world share the routing, transfer, birth
and ocean cooling code. Initial IDs are row-major. A new ID equals
`step * nx * nz + site_id`, where the fixed site IDs move with the
coordinate frame in cut-relocation tests.

- **Gap.** Create age-zero oceanic crust on the former cell owner's plate.
  A moving periodic source supplies thickness. All vacancies use this
  rule, including continental openings and small gaps from oblique motion.
  It can produce angular channels. There is no continental thinning model.
- **Overlap.** Keep one arrival, preferring continental crust. Within a type,
  the lower plate ID wins on the first step and priority reverses each step.
  Losing oceanic parcels exit the raster with no trench, arc or uplift.
  This is a bookkeeping rule for unsupported interactions. Sliding and
  crossing trajectories without a shared destination cause no deformation.
- **Continental collision.** Shared destinations of continental parcels
  indicate convergence at grid resolution. Distribute the losing continental
  thickness over surviving continental cells within 22 cells per axis.
  A wrapped triangular kernel favors cells with more remaining capacity.
  Each added meter of thickness gives 0.14 m of uplift. A 65 km thickness
  cap can flatten highlands, especially on small fragments. Excess exits
  the budget. No subduction or other boundary physics is modeled.

Continental elevation is `0.14 * (thickness_m - 32000)`. The uplift field
records the cumulative contribution already included in that thickness.
Ocean elevation uses the controlled spreading law with a buoyancy offset
of `0.5 * (thickness_m - 7000)`. A five-cell-wide periodic triangular
average represents local support when deriving elevation. It never changes
the transported arrays. Depth is measured below sea level with no flooding
or drainage analysis.

### Accounting and verification

`overlap_cells` counts destinations. A three-way overlap retires two IDs.
At every step, `created = gaps = removed = merged_continental + discarded_oceanic`.
For equal cell areas, the change in summed thickness equals
`created_thickness_m - removed_thickness_m + redistributed_thickness_m`.
The retired continental thickness includes both the redistributed amount
and `cap_loss_m`. Multiplying thickness sums by cell area gives volume.

| Seed | IDs created | IDs retired | Continental IDs merged |
| --- | ---: | ---: | ---: |
| 42 | 41,791 | 41,791 | 8,096 |
| 137 | 46,408 | 46,408 | 9,402 |
| 2026 | 42,814 | 42,814 | 15,224 |

The replay script compares every saved array exactly in the same environment
and checks total thickness to relative tolerance 1e-12. The controlled
collision starts across the x join with common z drift. Tests move both
state and forcing by (27, 13) cells and undo the shift after each step on
square and rectangular grids. All arrays must match exactly. Reduced
budget sums allow relative error 1e-12 or absolute error 1e-7 for summation
order. A separate translation test checks the corner and both cuts.

## Gate 4 · Continental layout and inherited structure

Run from `coarse-generator/`. The baseline was checked against all three
original runs and copied before changing the model. On a fresh checkout,
generate the gate 3 runs with both legacy switches first. Copy only once.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
uv run --no-sync pytest -q
uv run --no-sync python tests/verify_runs.py
mkdir -p ../runs/m4
test -d ../runs/m4/baseline || cp -r ../runs/m3 ../runs/m4/baseline
for seed in 42 137 2026; do
  for arm in legacy response assemblies; do
    case "$arm" in
      legacy) layout=legacy; collision=legacy ;;
      response) layout=legacy; collision=structured ;;
      assemblies) layout=assemblies; collision=structured ;;
    esac
    uv run --no-sync coarse-world --case tectonics --raster-only --steps 24 --seed "$seed" \
      --no-extension --layout "$layout" --collision "$collision" --assemblies 5 --fragments 10 \
      --out "../runs/m4/$arm/seed-$seed" || exit 1
  done
done
uv run --no-sync python tests/verify_layout.py
```

The suite passed 28 tests before the changes and 34 afterward. The second
verification script checks all original arrays and budgets against the
legacy replay. It verifies identical starting fields for the response-only
comparison, fixed plate seeds and velocities, gap origins and event totals.
It produces `runs/m4/comparison.csv` and `comparison-{42,137,2026}.png`.
See [the numerical audit](REVIEW.md) for results and limitations.

Under repository-root `runs/m4/`, each variant has `seed-42/`, `seed-137/`
and `seed-2026/` with the gate 3 files. The `baseline/` copy is untouched.
The `legacy/` replay adds diagnostics using the original response.
`response/` changes only the collision law. `assemblies/` uses both new
defaults. No adjustment to sea level, cell spacing, time, plate count or
color scale was made.

### Initial conditions and material history

- `--layout assemblies` places five unequal assemblies and ten smaller
  fragments by default. Set `--assemblies` and `--fragments` independently.
  Large centers are placed first using wrapped clearance. Each has a
  rotated central ellipse and four overlapping lobes. Fragments sample
  remaining space. A periodic coordinate warp and a margin field break up
  outlines. Counts specify seeds, so final islands can split or join.
  `--layout legacy` selects the original thresholded field.
- The `seed_province` array records ocean (0), ordinary continental crust
  (1), stable interior (2), or seeded inherited belt (3). Deep interiors
  are cores. Curved bands near zero contours of an independent periodic
  field mark inherited structure. Their starting deformation ages of 45–155
  steps are synthetic. These labels do not imply a simulated earlier event.
- `deformation_age` is −1 for no known event, increments on transport
  when known, and resets to zero at ≥100 m of thickening in one step.
  `age_steps` always follows crust formation. `province` overlays active
  collision (4) on the underlying label when deformation age is zero.
  Both histories travel with surviving parcels. Fresh ocean floor starts
  without inherited deformation. The province map shows all three frames.
- `--collision structured` assigns relative compliance 0.55 to cores, 1.8
  to seeded belts and 1 elsewhere. The upper bound on added thickness is
  55% of a parcel's original thickness, also respecting the 65 km safety
  limit. The original thickness is recoverable from current thickness
  minus cumulative uplift divided by 0.14. The load uses 30% local and
  70% broad triangular kernels with 8- and 22-cell support radii per axis.
  Each kernel normalizes by remaining capacity squared times compliance
  on continental cells. An offer q with room r yields q / hypot(1, q/r).
  Rejected material gets one further redistribution within the loaded
  footprint. The budget records any remaining loss as `cap_loss_m`.
  `--collision legacy` keeps the original hard limit and broad kernel.
- `boundary.npz` records final pre-resolution `arrivals`, `collision_load_m`
  and `thickening_m` plus cumulative per-site `gaps` and `overlaps`.
  `boundary.png` also distinguishes surviving gap parcels and narrow
  features. `uplift_m.png` shows accumulated uplift. The same fields
  appear for the legacy replay, where seeded labels are passive.
- `metadata.json` includes all periodic land components and their winding
  flags at each snapshot. Land means elevation strictly above the datum.
  Eight neighbors include diagonals crossing both cuts. Flood fill tracks
  unwrapped positions. Revisiting a cell with a nonzero whole-period
  displacement proves a loop in the corresponding direction. A component
  can cross a cut or cover a corner without winding around the world.

## Gate 5 · Continental extension and breakup

Run from `coarse-generator/` in the locked environment. The gate 4 comparison
was copied before changing the model. Keep that copy for the original
initializer and inheritance replay. For a fresh checkout, first generate
gates 3 and 4 using the legacy gap option in their commands above.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
mkdir -p ../runs/m5
test -d ../runs/m5/baseline || cp -r ../runs/m4 ../runs/m5/baseline
uv run --no-sync pytest -q
uv run --no-sync python tests/review_inheritance.py
for mode in limited sustained; do
  uv run --no-sync coarse-world --case "rift-$mode" --nx 192 --nz 128 --steps 6 --out "../runs/m5/$mode" || exit 1
done
for seed in 42 137 2026; do
  uv run --no-sync coarse-world --case tectonics --raster-only --layout hierarchy --seed "$seed" --steps 24 --out "../runs/m5/worlds/seed-$seed" || exit 1
done
for seed in 42 137 2026; do
  uv run --no-sync coarse-world --case tectonics --raster-only --layout hierarchy --no-extension --seed "$seed" --steps 24 --out "../runs/m5/instant/seed-$seed" || exit 1
done
uv run --no-sync python tests/review_extension.py
```

The original suite passed 34 tests. The extended suite passed 41. See
[map review and measured results](EXTENSION.md). The output root is
`runs/m5/`. The `worlds/seed-{42,137,2026}/` and `instant/seed-{42,137,2026}/`
directories use the same new initial fields. The second group reproduces
the previous handling of gaps. To run on the prior assembly sizes with the
new extension model, select `--layout assemblies`. Use `--no-inheritance`
to retain seeded labels but set all collision compliance to one.

### Reading the diagnostics

In each run, `evolution.png` shows the three elevation maps.
`thickness_m.png`, `extension.png` and `new_ocean.png` show material
thickness, accumulated logarithmic area stretch and surviving post-start
oceanic parcels. The numerical fields in each stage's NPZ have the same
names. Oceanic parcels start with zero continental extension. The extension
preview saturates at 1.2. The full values remain in the NPZ.
`boundary.npz` adds last-step masks `stretched` and `breakup`. The metadata
budgets count every step. A rift that broke earlier can have a zero
last-step breakup mask while spreading continues.

### Transport and accounting

Use the existing wrapped destination map to locate zero-arrival cells.
For each opening on continental material, test the **previous** local
state. Breakup requires both accumulated log stretch ≥ ln(2) and thickness
≤ 20,000 m. These are model choices for this experiment. There must also
be an opening in the current step. An eligible parcel elsewhere remains
continental. Openings already on oceanic crust continue to spread.

Before breakup each vacancy requests one cell of area from continental
columns in its wrapped 7 × 7 neighborhood. Each contributes an equal share
of that request. All requests are computed simultaneously. A donor with
total demand D has thickness and uplift contribution divided by (1 + D)
and adds log(1 + D) to its strain. The stretched sample receives the mean
of the reduced donor thicknesses, uplift contributions and strains. Each
donor retains one thinner column and supplies D columns' worth of that
thickness across the requests. Thus the split conserves total thickness
times cell area. A split gets a distinct sample ID, the previous local
plate and province, and the local rock and deformation ages advanced by
one step. The deformation clock continues to track collision history.
The separate extension field tracks stretching. Oceanic births use the
same age-zero transport, cooling and ID rules as the existing spreading case.

The budgets count sample IDs separately from new rock. For every step
`created = gaps = removed = continental_splits + ocean_births`.
`breakup_cells` is the subset of ocean births on previously continental
sites. Only ocean births contribute to `created_thickness_m`. Retired
thickness is measured after stretching. The existing thickness budget
and collision loss rules then apply. The two-plate controls prescribe
a remote oceanic removal zone to balance area.

The control tests place the rift on the x cut, then move both state and
forcing by (24, 11) cells on 96 × 96 and 107 × 63 grids. They compare
every field and elevation exactly after translation at each step. Reduced
budget sums allow relative error 1e-12 or absolute error 1e-7. The general
thickness balance uses relative tolerance 1e-12. The review maps center
the opening along x and it crosses the z cut.
