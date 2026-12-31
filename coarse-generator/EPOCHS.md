# Seeded plate reorganization

[Paired measurements](../runs/m8/summary.csv) · [Plate lifetimes](../runs/m8/lifetimes.csv) · [Declared seeds](../runs/m8/seeds.txt)

The experiment covers the original 42, 137 and 2026 and the predeclared
7, 61, 311, 997 and 4093. All 16 runs use 512 × 512 equal cells, 24 steps,
the unchanged hierarchy, sea level 0 m, structured collisions, extension,
subduction and oceanic arcs. Each pair had exactly identical starting arrays
and motions. The fixed runs reproduced all prior snapshot arrays for the
original three seeds. The previous results remain in `runs/m7/` with a
separate copy of its arc-enabled results and generator in `runs/m8/baseline/`.

## Lifecycle audit

The fixed experiment draws a permutation of eight nonzero unit-grid
directions once. The eight initial plate IDs are the only possible owners.
Surviving material translates with its owner. Which plate covers a site can
change through transport and overlap resolution. A gap inherits the old
local plate ID during repair, continental stretching, breakup or ocean
spreading. None of these operations creates a plate. Wrapped face contacts
can change under fixed motion, as in seed 2026. There is no merger,
retirement or reassignment of existing crust to new owners in the baseline.

The comparison measures unwrapped motion of original surviving IDs. For
each ID, net displacement is the norm of summed velocity, travel is the
sum of norms, and plate size is the square root of its original owner's
starting area in cells. Averages give each seed equal weight. Fixed motion
covers 24 to 33.94 cells in 24 steps. Motion changes increase mean travel
slightly while reducing net displacement.

| Mean over eight seeds | Fixed | Epochs |
|---|---:|---:|
| Travel, cells | 28.58 | 29.22 |
| Net displacement, cells | 28.58 | 26.07 |
| Net as % of world width | 5.58 | 5.09 |
| Net as % of original plate size | 15.72 | 14.33 |
| Median water distance to land, cells | 14.90 | 14.53 |
| 90th percentile distance, cells | 34.48 | 33.80 |

## Motion and failure rule

Use `--epochs` to enable the experiment. A stored state at step t contains
the velocity for t to t+1. Every six steps each eligible plate independently
turns −45°, 0° or +45° with equal probability. The random stream is keyed
by seed, epoch and plate. Each velocity component remains in −1, 0, 1.
The step 24 schedule describes the next interval, outside the observation.

1. After transport, find faces where a neighbour recedes along the parent's
   stationary axis. Require normal separation above 0.25 cells per step and
   an outward normal component above 0.45. Both opposite sides must have
   at least max(4, 10% of square root of current plate area) qualifying faces.
2. Treat opposing boundary pull as a coarse proxy for tension. Locate the
   zone where distances to those two sets differ by at most six cells.
   Distances use the rectangular periodic metric. This favors a medial zone
   and is axis-limited by the integer velocities. It does not solve stress
   or model strain continuously throughout the plate.
3. Consecutive exposure travels with surviving parcels within an epoch.
   A material column outside the zone loses the streak. Newly sampled IDs,
   including gap repairs, start at zero. Per step add 0.21 plus 0.10 times
   existing log extension (limited to 0.7), plus 0.10 times fractional
   thinning relative to 35 km continental or 7 km oceanic crust (fraction
   limited to ±0.5). Add 0.04 for seeded deformation belts and subtract
   0.06 for stable cores when inheritance is enabled. Limit the increment
   to [0, 0.25]. This dimensionless damage index tracks incipient failure.
   The rigid parent creates no extra area from this calculation.
4. At epoch end, temporarily exclude cells with damage ≥1, requiring at least
   four consecutive exposures. Label components before and after exclusion
   with eight-neighbour connectivity across both cuts. Each pulling side
   must identify one substantial block touching at least three of its
   qualifying faces. The two blocks must have been connected before the
   cut, must now be separate, and must each occupy at least 32 cells and
   12% of the parent. Even a diagonal bridge can prevent the split.
5. Transfer the smaller connected block to a fresh ID, choosing the positive
   side in an area tie. The failed strip stays with the parent. Only the
   ownership field changes at handoff. The daughter inherits the parent's
   arc polarity proxy and tangential velocity, adding one cell per step
   toward its own pulling side. Both skip the simultaneous scheduled turn.
   Subsequent actual openings use the existing continental thinning,
   breakup and spreading rules. Limited rifts can stop without splitting.

No geographic targets or seed-specific production rules are used. Fixtures
are confined to tests. Plate retirement remains follow-on work. A subducted
parcel ends a sample history. The model does not infer extinction, merge
small remnants, or recycle IDs. All observed plates still had material at
the end, so every lifetime is right-censored.

## Results

Two of eight epoch worlds split. Of 66 parent assessments at epoch ends
with opposing pulls, 64 did not split. These are repeated assessments, not
independent geological trials. There were 304,036 fixed and 278,913 epoch
seafloor births across the batch, separate from the two daughter IDs.

- [Seed 137 handoff](../runs/m8/epochs/seed-137/handoff-8.png) at step 6
  gave plate 0 a daughter 8 of 7,413 cells with velocity (+1, −1). It
  retained 7,313 cells after 18 observed steps.
- [Seed 61 handoff](../runs/m8/epochs/seed-61/handoff-8.png) at step 24
  gave plate 3 a daughter 8 of 12,345 cells with velocity (+1, +1). There
  are zero subsequent steps in the comparison. All original plates in
  both arms were present for the full 24 steps.

Adjacency means any shared wrapped cell face. Fixed motion added two pairs
and lost one, all in 2026. Epoch motion added ten and lost three. Seed 137
gained five and lost two, 61 gained three, and 2026 gained two and lost one.
The other five epoch runs kept their pair sets. Contacts involving the
new IDs account for eight additions.

The linked maps use ±6,000 m throughout. The first two numerical columns
rank the largest three wrapped land components by cell count. The distance
columns show median and 90th percentile water clearance in cells.
The last column describes the largest flagged interior in each epoch run.

| Seed | Fixed land | Epoch land | Fixed water | Epoch water | Interior / gateway |
|---|---|---|---|---|---|
| [42](../runs/m8/comparison-42.png) | 27794, 17826, 10645 | 28995, 11034, 10664 | 16.0 / 36.2 | 15.0 / 34.7 | 91.2 / 41.0 |
| [137](../runs/m8/comparison-137.png) | 39304, 17589, 6404 | 33251, 20584, 6404 | 14.6 / 33.5 | 14.8 / 34.8 | 99.7 / 41.0 |
| [2026](../runs/m8/comparison-2026.png) | 20309, 16375, 15914 | 32272, 16529, 16218 | 15.0 / 36.8 | 14.8 / 34.2 | 107.9 / 37.5 |
| [7](../runs/m8/comparison-7.png) | 37435, 18937, 17228 | 35899, 18539, 16954 | 14.3 / 34.0 | 14.3 / 32.4 | 83.0 / 51.0 |
| [61](../runs/m8/comparison-61.png) | 43882, 15238, 14056 | 35316, 20548, 9020 | 14.6 / 33.9 | 13.0 / 30.0 | 83.6 / 47.2 |
| [311](../runs/m8/comparison-311.png) | 55324, 11606, 4176 | 24822, 24208, 11790 | 15.1 / 31.3 | 15.6 / 33.2 | 103.8 / 47.4 |
| [997](../runs/m8/comparison-997.png) | 32257, 23994, 12664 | 57212, 12672, 7319 | 14.3 / 35.1 | 14.0 / 34.7 | 103.3 / 42.3 |
| [4093](../runs/m8/comparison-4093.png) | 56408, 10324, 8944 | 70418, 10513, 5178 | 15.3 / 35.0 | 14.8 / 36.2 | 103.3 / 63.9 |

### Reading the water diagnostics

Land is eight-connected above the datum. Water routes use four neighbours
to avoid escaping through diagonal land contacts. The periodic Euclidean
distance transform measures each water cell's distance to the nearest land
cell centre. The broadest waters of the largest connected water body
(clearance ≥80% of its maximum) serve as open-water references. A priority
flood finds the widest possible route to any such reference, maximizing
its minimum clearance. Closed components have no gateway.

Group connected cells whose clearance exceeds their escape clearance.
At each group's broadest point, compare its local disk diameter (navy)
with the bottleneck disk (red) on a widest route. Both widths are
2 × clearance − 1 cells. Flag interiors at least 11 cells wide with a
gateway at most 65% as wide. These are screening estimates. A remote
constriction can control escape and a group can have several mouths.
They do not by themselves establish a distinct sea. The measured locations
only select review windows after generation. Paired windows show the same
coordinates and include neighbours beyond the cuts.

## Reproduction and outputs

Work in `coarse-generator/`. The one-time archive was made before editing.
The original suite passed 58 tests. SciPy was added for periodic spatial
queries, connectivity and distance transforms.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
mkdir -p ../runs/m8/baseline
cp -r ../runs/m7/{on,comparison-*.png,summary.csv} src tests pyproject.toml uv.lock ../runs/m8/baseline/
uv run --no-sync pytest -q --tb=short
uv add scipy
```

Keep the archive intact for repeats. Run the following with the updated lock.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
uv sync --locked
uv run --no-sync pytest -q --tb=short
bash tests/run_epochs.sh
uv run --no-sync python tests/review_epochs.py
uv run --no-sync python tests/review_splits.py
git diff --check
```

The batch script runs the equivalent of these smoke commands for each seed.

```sh
uv run --no-sync coarse-world --case tectonics --seed 137 --steps 24 --subduction on --ocean-arcs on --out ../runs/m8/fixed/seed-137
uv run --no-sync coarse-world --case tectonics --seed 137 --steps 24 --subduction on --ocean-arcs on --epochs --out ../runs/m8/epochs/seed-137
```

All 69 tests passed. Controls include a failed bridge, discontinued tension,
sliding repairs, a diagonal corner connection and full splits on 80 × 80
and 100 × 59 grids. Translations (+36, −17) gave identical fields with
budget tolerances of 1e−12 relative or 1e−7 absolute. The batch review
checks ancestry-aware transport, age, identity, thickness balances and
matching starts. Every observed split was replayed and all physical material
fields compared exactly across the handoff.

Each `../runs/m8/{fixed,epochs}/seed-*/` contains the start, middle and end
maps and numerical states, `lifecycle.json` (events, velocity history, areas
and adjacency), `metadata.json` (budgets and component winding), `births.npz`,
`boundary.npz`, `water.json` and `water.npz`. The original velocity metadata
key holds the initial velocity table. The lifecycle log is authoritative for
later motions. Handoff NPZ files store pre/post ownership and material evidence.
