# Long-horizon validation

[Summary figure](../runs/m9/summary.png) · [Motion and turnover](../runs/m9/motion.csv) · [Budgets](../runs/m9/balance.csv) · [Coverage](../runs/m9/coverage.csv) · [Commands](#reproduction)

## Decision memo

**Prototype a conservative moving boundary before extending the solver.**
The 24-step maps were early snapshots. On seed 2026, surviving original
samples moved exactly as commanded, averaging only 5.09% of a world width
net. By 192 units the six-unit schedule produced 29 persistent contact
additions, but frequent changes cut net displacement to 77 cells over 229
cells of travel. Holding directions for 24 units brought net motion to 193
cells. No initial plate geometry is reapplied.

**Long runs demonstrate rearrangement, with unreliable material turnover.**
The controlled common-drift experiment overconsumed oceanic samples by
120% at the finest timestep despite zero final position residual. Seed
2026 also failed to retain half of incoming continental collision thickness.
Do not calibrate either problem away. A targeted change fixes intermittent
trench and arc activity independently of crust deletion. Leave the archived
overlap rule available for comparison.

**Spatial arrangement is the stronger crowding control in this batch.**
Reducing initial dry area from 37.7% to approximately 30% raised the mean
fraction of marine water at least 48 cells offshore from 1.3% to 3.0%.
At precisely matched 30% dry area, clustering fragments raised it from
2.9% to 14.3%. This effect predates transport. The placement experiment
remains separate from the defaults. Neither eight initial maps nor four
long epoch runs establish a universal target, realistic geological rates,
or a stable long-term balance.

## What the solver does

Initialization assigns independent crust, structure and eight irregular
periodic Voronoi owners. The plate sites then leave the simulation.
`site_id` encodes birth coordinates and samples a volcanic supply field.
Each owner translates rigidly. Every step forward-maps all columns, resolves
overlapping arrivals, fills vacancies and derives boundaries from the
resulting raster. Ownership of a surviving ID changes only at a split.
A coordinate can change owner whenever arrivals displace its previous
occupant. Two owners are adjacent if they share any wrapped face.

- Continental arrivals have priority. Like-type priority alternates by ID,
  except that in closing ocean pairs the older initial plate mean goes down.
  A six-cell local normal and closing projection above 0.25 cells per time
  unit distinguish physical convergence. Mixed and eligible ocean pairs
  consume ocean crust. Continental collision redistributes shortening with
  finite capacity. Other closing losses are logged as unsupported.
- Gaps reuse the old local plate ID. The back-traced pair must separate
  faster than 0.25 to stretch continental material or form ocean floor.
  Rupture requires prior log stretch ≥ ln 2 and thickness ≤20 km.
  Otherwise a non-opening vacancy copies local rock and advances its clocks
  under a fresh repair ID. Nonclosing losers are numerical deletions.
  These operations can pin margins and create isolated samples. A repair
  cannot directly earn a new-floor label or an instant damage streak.
  Old raster geometry can still influence later normal estimates and splits.
- Every six units the [epoch rule](EPOCHS.md) can separate a previously
  connected body across sustained tensile damage. It requires two substantial
  blocks under wrapped eight-connectivity. The smaller departs with an
  independent velocity and inherited material. Scheduled turns are at most
  one compass sector. No plates are explicitly retired, merged or deleted
  by size. Zero occupied area is reported separately from formal retirement.

## Audit and map index

All eight declared seeds ran both 24-step configurations. Every shared
material and elevation array at 0, 12 and 24 matched the saved runs exactly.
The six longer histories are indexed below. Global maps use the original
cuts with elevation limits ±6,000 m relative to the indicated constant
datum and age limits 0–550. Dotted or dashed lines mark original cuts in
unwrapped tracks and recentered regional views.

| Seed and maps | Tracks, area, boundary and adjacency histories | Active IDs / allocated at 192 | Net / travel, cells | Persistent gains / losses | Original IDs left |
|---|---|---:|---:|---:|---:|
| [2026 fixed](../runs/m9/fixed/seed-2026/maps.png) | [History](../runs/m9/fixed/seed-2026/history.png) | 8 / 8 | 213 / 213 | 7 / 2 | 27.7% |
| [2026 epochs](../runs/m9/epochs/seed-2026/maps.png) | [History](../runs/m9/epochs/seed-2026/history.png) | 11 / 11 | 77 / 229 | 29 / 15 | 31.1% |
| [2026 sustained](../runs/m9/sustained/seed-2026/maps.png) | [History](../runs/m9/sustained/seed-2026/history.png) | 15 / 15 | 193 / 227 | 39 / 14 | 30.9% |
| [42 epochs](../runs/m9/epochs/seed-42/maps.png) | [History](../runs/m9/epochs/seed-42/history.png) | 12 / 12 | 86 / 232 | 19 / 10 | 27.2% |
| [137 epochs](../runs/m9/epochs/seed-137/maps.png) | [History](../runs/m9/epochs/seed-137/history.png) | 12 / 12 | 109 / 230 | 22 / 9 | 33.7% |
| [61 epochs](../runs/m9/epochs/seed-61/maps.png) | [History](../runs/m9/epochs/seed-61/history.png) | 16 / 17 | 78 / 233 | 53 / 22 | 39.4% |

Net and travel average over surviving time-zero IDs at the reported time.
The denominator for plate-relative motion is each sample's original
square-root area in cells. History records every ID loss, including those
absent from endpoint metrics. The stratified tracks start with 128 samples
per initial plate, without replacement of losses. The plots take the first
nine in each stratum before observing their fate. For every live tracer the
unwrapped path is reconstructed from observed locations by shortest periodic
increments and compared with integrated commands. All grid IDs are checked
on every update through their last successful move. A terminal record keeps
the last observed state and includes the unsuccessful attempted command.

The common drift vector integrates area-weighted plate velocities. Pairwise
relative travel and net displacement over each uninterrupted adjacency
appear in each `adjacency.csv`. Mean neighbour speed weights each active
pair once per interval. Persistent gains last ≥4 observations. Persistent
losses require ≥4 following observations without that pair. Recontacts can
count again. One-observation contacts bounded on both sides are flicker.
There was one such pulse for seed 42 and zero for the other long runs.
Individual raster sites can switch type much more often. See `events.npz`
for the full time series and `history.json` for counts.

### Seed 2026

At 24 units the epoch run kept 88.0% of initial site owners and 86.8% of
original samples. Raw age correlation with the initial map was 0.488, falling
to 0.142 at 192. Net displacement rose from 26.0 to 77.1 cells (14.3% to
43.7% of starting plate width). Removing common drift gives 24.1 and 78.9
cells. At 192 mean neighbour speed was 1.57 cells/unit. The sustained run
reached 112.4% of starting plate width net. Its 24-unit turn interval was a
sensitivity test, with the same six-unit failure checks.

Site ownership at 192 still agreed with the initial map at 56.2% of cells
under frequent turns, 42.2% with fixed motion and 32.8% under sustained
turns. An owner ID can cover successive generations of seafloor. The
frequent-turn run lost 116,061 original IDs to subduction, 61,730 to
collision, 129 to unsupported convergence and 2,716 to numerical removal.
It ended with 36 disconnected pieces outside each owner's largest body
combined, 22 of at most eight cells. Of 5,619 cells in those pieces, 284
were repairs and 4,821 were physical ocean births. The apparent fragments
therefore include both sources. These counts describe surviving samples
and cannot establish the origin of every detached shape.

### Ancestry and material memory

[All plate lives](../runs/m9/lifetimes.csv) · [Cohorts from t = 24](../runs/m9/memory.csv)

- [137 before, during and after](../runs/m9/epochs/seed-137/handoff.png).
  At t = 6 plate 0 (0, −1) gave daughter 8 (+1, −1) 7,413 cells, including
  2,212 continental. It peaked at 8,285 and held 1,243 at 192. Only 76
  members of its birth cohort remained then, all subsequently deformed.
- [61 before, during and after](../runs/m9/epochs/seed-61/handoff.png).
  At t = 24 plate 3 (0, +1) gave daughter 8 (+1, +1) 12,345 cells,
  including 2,130 continental and 588 seeded belt cells. At 192 the owner
  held 4,639 cells. Of 1,263 surviving birth samples, 139 retained seeded
  belts and 494 had subsequent deformation. Its birth at the old endpoint
  gave no earlier evidence of independent movement.
- Plate 9 in seed 61 first appeared at 66 and last occupied a cell at 150.
  Its final sample went down at 151. Its ledger also contains 111 numerical
  losses, 72 collisions and eight unsupported removals. This is observed
  exhaustion of an ID, with no explicit retirement event. Other lives at
  the endpoints are right-censored, including births exactly at 192.

Cohorts overlap. The analysis joins IDs, checks surviving ages advance by
elapsed time and seeded provinces remain identical, and detects later
significant deformation by comparing deformation clocks. Of 14,633 seeded
belt IDs present at 24 on 2026 epochs, 7,001 survived at 192 and 3,842 of
those were reworked. Of 43,383 collision-uplifted samples, 14,165 survived
with residual uplift and a positive deformation age. Active opening,
trench, belt and arc contributions are event fields. Among 22,253 samples
exposed to volcanic relief at 24, 6,962 survived, 1,624 under an active
source at 192. The model stores no volcanic deposit mass or permanent
volcanic construction. Prior exposure alone is all that can be traced.

### Budget and limits

Sample count is an occupancy ledger. The material proxy is summed column
thickness at equal cell area. Multiplying by cell area gives a volume
proxy. Density and mantle exchange are unsolved. The ledger checks each
step's change against new ocean thickness plus repair copies minus all
retired thickness plus redistributed collision thickness. Splitting
existing continental columns redistributes their volume. An ownership
transfer changes neither sum. Across all runs the largest absolute
unexplained step residual was 1.91 × 10⁻⁶ m or less in the sum.

For 2026 epochs over 192 steps, 393,705 ocean births, 16,484 stretched
columns and 16,996 repairs balance 343,023 subductions, 71,909 collisions,
455 unsupported losses and 11,798 numerical removals. Numerical repairs
added 242 million summed metres and numerical deletions removed 121 million.
The collision rule returned 1.72 billion of 3.47 billion incoming summed
metres. The remaining 1.74 billion is explicit unretained shortening
(`cap_loss_m`), a major modeling loss even though the arithmetic closes.
Continental area fell from 44.38% to 24.16%. No column reached 65 km,
but 33,351 were within a metre of their relative growth limit. Peak raw
height was 6,284 m, with 143 cells above the display limit. Extending time
does not yield a demonstrated steady state.

## Refinement and architecture

[Source activity](../runs/m9/refine/pulses.png) · [Numeric refinement](../runs/m9/refine/results.json) · [Common drift](../runs/m9/drift.csv)

One model unit is the original update interval. Motion is bounded by one
cell per axis per numerical step. At full speed a component crosses one
cell (2,609.0625 blocks) per unit. The age-depth anomaly decays on 75 units,
so 192 units cover 2.56 e-folds and 32 damage windows. The relative
motion, measured travel and these process times are the geological analogue.
There is no independently calibrated conversion to years.

The original raster has no fractional degrees of freedom. The validation
adapter accumulates signed per-plate remainders and sends only whole
increments into the existing solver. The 128 × 96 probe runs 48 units at
dt = 1, ½, ¼, with identical prescribed 0.75-cell moving components and
12-unit direction epochs for seed 2026. No endogenous splitting in this
probe. Initial conditions and commands are saved together with results.
Ages advance by dt, polarity and normal tests use physical velocities,
alternating priority and ridge sampling use elapsed model units. Opening
and shortening are driven by area crossed, with no second multiplication
by dt. Collision resets are per material event. Outputs are indexed by
elapsed time independently of the number of numerical updates.

The synchronized schedule had identical final owners and consumption counts
at all three resolutions. Mean absolute elevation difference from dt = 1
was 6.6 and 12.2 m at the finer steps. Birth times, sampled ridge material
and event timing still matter. Mean active arc cells fell from 817 to 409
to 204. With steady controlled convergence, consumption stayed at 3,456
cells while mean arc area fell from 1,080 to 540 to 270 cells.

**Targeted correction.** The old source disappears on any update without
a winning overlap. The optional `--face-relief` evaluates the same polarities,
physical convergence and relief profiles on actual adjacent faces after
transport. It leaves deletion and collision rules unchanged. The control
then had 1,440 active arc cells at every resolution and the seeded means
were 1,344, 1,346 and 1,347. The refinement script checks identical IDs,
ages, thickness, extension and collision uplift with this switch off and on.
It changes the spatial support of active sources, so it remains opt-in.
The long comparisons preserve the original source rule.

**Falsification by adding common drift.** A follow-up control compares
velocities (0.3125, 0) and (0.75, 0.4375) along x, each with a 15-cell
relative advance over 48 units. Across 96 rows both should consume 1,440
samples. The first does. In the second, independently accumulated integer
crossings alternately overtake and retreat. The solver commits a deletion
on each closing overlap. Later raster repair cannot bring back the lost
ID. Counts classified as subducted rise from 1,728 to 2,592 to 3,168 as
dt decreases, accompanied by 288, 1,152 and 1,728 numerical removals.
Both final command remainders are zero. This fault survives the source
correction. It is distinct from moving the export cut, which passes.

**Migration gate.** Keep the initializer, histories, material IDs and clocks,
periodic coordinates, crust rules, diagnostic exports and renderer.
Prototype two translating material patches with continuous unwrapped
positions and a shared interface on the rectangular torus. Account once
for swept area using relative normal motion, retain partial cells and
carry area-weighted thickness and provenance. Rasterize for export.
Start with the straight drift control and an oblique seam-crossing shear
case. Require the same 1,440 cell-equivalents consumed in both frames,
no shear loss, stable ledgers under timestep and cut shifts and no
repair dependence before tackling general topology. Separately assign
a physical reservoir or explicit fate to rejected collision material.
No replacement solver was implemented here.

## Coverage and spatial arrangement

[Full coverage table](../runs/m9/coverage.csv) · [Matched-area experiment](../runs/m9/layout.csv) · [Example layout panel](../runs/m9/layout/137.png)

Dry land is elevation strictly above the datum. Marine water is the
largest four-connected wrapped component at or below it. All remaining
water is enclosed under that convention. Fractions use all cells for
dry, marine, enclosed and continental coverage. Continental coverage
counts crust type independently. Land ranks use eight-connectivity.
Ocean distances are Euclidean centre-to-centre distances on the torus.
Far-water shares use marine cells only. Each draw comes from stream 9,
triangular (0.60, 0.70, 0.80). A search chooses the closest reachable
initial marine fraction, allowing discrete basin connections. Each
datum stays fixed. Sea level does not drive transport, so three datums
were evaluated on the same arrays. No final state was flooded to fit.

| Seed 2026 epochs, drawn target 61.83% | Dry | Marine | Enclosed | Continental | Largest land components, cells |
|---|---:|---:|---:|---:|---|
| 0 | 38.08% | 61.83% | 0.10% | 44.38% | 42439, 21600, 11977 |
| 24 | 34.64% | 65.24% | 0.11% | 42.03% | 34071, 17326, 16685 |
| 96 | 26.83% | 72.28% | 0.08% | 33.31% | 27819, 13195, 10914 |
| 192 | 19.09% | 80.88% | 0.04% | 24.16% | 11452, 10103, 6166 |

The zero-datum marine fractions for this seed at 24 and 192 were 66.72%
and 81.35%. At the drawn datum the four long epoch seeds finished at
85.79%, 82.97%, 81.18%, 80.88% for 42, 137, 61, 2026 respectively.
Even with close final dry fractions on seed 2026 (17.5–18.6% at zero),
the share of marine water ≥48 cells offshore was 29.5% fixed, 2.9% epochs
and 23.5% sustained. Arrangement can also change during evolution.

For the eight-seed initialization-only factorial, every map has 30% dry
land by initial quantile. The wider size experiment changes the primary
radius coefficients from 0.18 + 0.35 times the rank factor to 0.135 + 0.46
times it. The clustering experiment samples fragment centres in a clearance
band near previous assemblies or fragments. No silhouettes, preferred
coordinates or seed exceptions. The combined variant averages 13.6% far
water versus 14.3% clustering only, 4.5% wider only and 2.9% original.
Wider sizes alone reduced far water on 2026. No variant was promoted.

### Candidate water regions

[Footprint measurements](../runs/m9/basins.csv) · [42](../runs/m9/epochs/seed-42/basin.png) · [137](../runs/m9/epochs/seed-137/basin.png) · [61](../runs/m9/epochs/seed-61/basin.png) · [2026](../runs/m9/epochs/seed-2026/basin.png)

At zero datum, screen the largest candidate at t = 24 using the existing
[clearance rule](EPOCHS.md). Take the connected interior above the widest
escape bottleneck, expand by that clearance, intersect with marine water,
and hold this window fixed. At each time flood its wet interior from
the same centre. Outside the footprint, flood from marine cells with
≥80% of maximum clearance. Group touching exterior rim cells with routes
to those references and draw a four-neighbour path through each group.
Routes can rejoin. These crossings are sensitive to the window and do
not count independent straits. Raw masks and path indices are saved.

On 2026 the reference clearance grew from 30.4 to 54.5 cells and fell
to 5.4 by 192. Its t = 24 interior and widest exit were 107.9 and 37.5
cells wide, yet multiple paths lead out. On 137 the reference was dry
at 96. The windows were selected for a broad interior at 24, so earlier
and later comparisons describe local change only. Neither fresh
seafloor nor a clearance ratio establishes the birth of a new ocean.

## Reproduction

Run in `coarse-generator/` with the locked environment. Pre-change copies
are under `../runs/m9/baseline/`. The initial suite passed 69 tests.
The predeclared [plan](tests/horizon_plan.json) covers all eight seeds
and all checkpoints. The 17 simulations took 135 wall seconds with three
workers within 720 seconds. Individual timings are in `history.json`.
The main analysis scripts took about 65 seconds in total, within the
360-second analysis budget. The final suite passed 85 tests. Numerical
fields were identical after undoing cyclic shifts on 72 × 72 and
100 × 59 controls, with budget tolerances 1e−12 relative or 1e−7 absolute.
The suite also covers diagonal corners, shear and stopped rifts.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
# One-time archive on the original checkout only
mkdir -p ../runs/m9/baseline
cp -r ../runs/m8/{fixed,epochs,seeds.txt,summary.csv,lifetimes.csv} src tests pyproject.toml uv.lock ../runs/m9/baseline/
uv run --no-sync pytest -q --tb=short
```

Keep that archive for repeat runs.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
set -eo pipefail
bash tests/run_horizon.sh
uv run --no-sync python tests/refine_horizon.py
uv run --no-sync python tests/horizon_drift.py
OPENBLAS_NUM_THREADS=1 uv run --no-sync python tests/horizon_coast.py | tee ../runs/m9/coast.log
uv run --no-sync python tests/horizon_metrics.py
uv run --no-sync python tests/horizon_layout.py
uv run --no-sync python tests/horizon_panels.py
uv run --no-sync python tests/horizon_basins.py
uv run --no-sync python tests/horizon_summary.py
uv run --no-sync coarse-world --case tectonics --nx 128 --nz 96 --seed 137 --steps 24 --epochs --ocean-arcs on --subduction on --ocean-target --face-relief --out ../runs/m9/probe
uv run --no-sync pytest -q --tb=short | tee ../runs/m9/tests.txt
git diff --check
```

Use `--ocean-target` alone for the specified distribution or supply three
numbers for a different triangular range. Omitting both new switches
preserves the previous defaults.

Each `../runs/m9/{fixed,epochs,sustained}/seed-*/` has `maps.png`,
`history.png`, `history.json`, `budget.csv`, `adjacency.csv`, numerical
`t*.npz` snapshots and `tracers.npz` with column names. In `events.npz`,
loss columns are ID, source flat index, owner, cause, crust type, birth
source, time. Birth columns are ID, owner before any handoff, birth source,
crust type. Divide ID by grid area with remainder to recover update and
birth site. Boundary maps are indexed by update minus one. Codes 0–7
denote interior, neutral, opening, collision, mixed subduction, other
convergence, repair and ocean pair. Site codes have priority at multiway
contacts. Use the source ledger for counts.
