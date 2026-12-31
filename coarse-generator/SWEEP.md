# Relative motion, marine coverage and continental scale

[Review panel](../runs/m10/review.png) · [Decision memo](../runs/m10/decision.md) · [Recorded commands](../runs/m10/commands.sh)

The 512² default, cell pitch of 1,335,840 / 512 blocks, independent
dimensions, initialization, sea-level options and epoch rules are unchanged.
All fields are indexed by (z, x). Every neighbor, translation and distance
calculation wraps both axes.

## Replay

Run from `coarse-generator/` with the locked environment. Use a fresh output
name. The replay script creates that directory exclusively. It uses the
preserved source tree for the original arm and current code for the other arm.
The old fixed, epochs and sustained outputs stay under `../runs/m8` and
`../runs/m9`. Their SHA-256 manifests verified after this study.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl
uv run --no-sync pytest -q --tb=short
bash tests/sweep_replay.sh ../runs/m10-repeat
```

The original commands, including the standalone CLI smoke test, are in
`../runs/m10/commands.sh`. To use an earlier CLI with the original solver,
prefix the command with `PYTHONPATH=../runs/m10/baseline/src` and pass
a new output path. The original M9 summary, maps and history were PNGs here.
`tests/horizon_summary.py` plots classified counts in CSV order, uses the
six-unit epochs arm for marine coverage, and averages the four initialization
options by position. `tests/horizon_panels.py` draws the saved NPZ fields,
fixed calibrated datum, unwrapped tracer paths and history. Its boundary
stack counts destination sites. Neither plot supplies a volume budget.

For 2026, archived 192-unit survivor means were 229.21 cells traveled and
77.07 net with six-unit turns, versus 226.80 traveled and 192.72 net
with 24-unit turns. The sustained arm ended with 15 occupied IDs and 46
adjacencies. All new long comparisons use 24-unit turns and six-unit damage
checks. No speed changes. The initial draw is independent of plate RNG.
The original 2026 sustained run matches every archived field at 0, 24, 96
and 192. See `differences.csv` for deviations of the corrected run.

## Physical gate

Before editing the solver, the drift CSV replay matched byte for byte.
The fixture has 128 × 96 cells with thickness 7,000 m. Older ocean 0
occupies x ≥ 64, younger ocean 1 overrides at the join x = 0. Velocities
in x are 5/16 + d and d. Each update covers (t, t + dt] for 48/dt updates,
including the last and excluding the initial state. Count the convergent
join once, over all 96 rows. The other contact at x = 64 opens. It cannot
supply a second sink. The relative sweep is 15 columns, 1,440 cell areas
and a thickness sum of 10,080,000 m. Multiplication by cell pitch squared
gives 68,616,647,859,375 m·block². This is geometric volume in the native
units. There is no density or physical block-to-metre conversion assumed.

| dt | Stationary debit | Old d=7/16 debit | Old error in summed metres | Old numerical losses / fills each | Corrected debit |
|---|---:|---:|---:|---:|---:|
| 1 | 1440 | 1728 | 2,016,000 (20%) | 288 | 1440 |
| ½ | 1440 | 2592 | 8,064,000 (80%) | 1152 | 1440 |
| ¼ | 1440 | 3168 | 12,096,000 (120%) | 1728 | 1440 |

The original subduction volume actually left plate 0. The old drifting
runs had 2,016, 3,744 and 4,896 two-way contested cells respectively.
All lost IDs disappeared, and no subducted ID appeared twice. Both the
old and new budgets close. A closed total can hide simultaneous excess
creation and destruction.

**First divergence.** The old fractional probe independently truncated
the two world displacements. At dt=1 the drifting shifts at t=2 were (1,0)
after only 0.625 relative cell. At t=5 they were (0,1). The physical normal
projection still had the correct sign. The first kind of overlap displaced
the older slab and created ridge floor at the opposite contact. The reverse
overlap was rejected as physical, lost an ID numerically and copied a column
into a repair hole. Summing just positive releases overcounted approach.
No duplicated contact stamps or relabeled repair debits were needed.
In this fixture the default relief is evaluated on post-step faces, even
without an arrival. It takes the strongest local ribbon. Ordinary production
relief follows the selected physical events. Neither multiplies amplitude by
the count. Supply is indexed on fixed sites, so translating the contact can
change the sampled arc amplitude.

**Update.** In `refinement.relative_steps`, sort commanded components by
speed on each axis. Accumulate signed position errors. Each adjacent speed
difference releases whole cells only after accumulating the corresponding
relative width. Equal speeds release nothing. Reconstruct shifts by prefix
sums, using the lower median speed as the reference. Translate the complete
result by the reference's released displacement, including filled openings.
Site-dependent forcing is sampled at the final coordinates. A signed remainder
carries through turns. Opposing debt must clear before a new strip is released.
Roundoff within 1e-12 cell of a whole release is snapped for the decision only.
The residual retains the original signed error. This also fixed an extra
decimal d=0.1 check that initially delayed the 15th release. Ordinary whole-cell
commands pass directly to the same geometric sweep with zero fractional carry.

Before arrival competition, `subduction.swept_slabs` calculates the set
of old oceanic source squares translated into each eligible upper mask
in the upper plate frame. For a down square i and upper owner b, test
i + displacement[down] − displacement[b] on the **old** partition.
This integrates the newly entered area of translated lattice masks. It is
exact for whole translations of straight strips. The contact normal and
speed gate use the old upper location and commanded velocities. The existing
six-cell estimator, minimum resolved speed >0.25, mixed priority and frozen
ocean age polarity with plate-ID tie break remain. The old world-destination
normal could sample a different neighborhood after common translation.

Each square carries its own thickness. A corner crossed on two faces still
authorizes just one source. Source/upper pairs also resolve closing ocean
ties. The final winner must match an authorized pair to spend the column.
Mixed collisions can consume separate slabs at one destination. Ocean-only
three-way ties remain unsupported. Unique requested columns left over are
reported as `unfulfilled_columns` and `unfulfilled_m`. They expire because
a new owner or lost source invalidates their geometry. They never become
credit to delete an unrelated ID. Unresolved raster losses stay visible
as unsupported or numerical. There is no subcell reservoir of individual
rock fragments. Irregular, rapidly changing multibody contacts remain a
lattice approximation. The sum of multiple speed-class remainders can
exceed one cell. This gate does not establish general continuum convergence.

**Checks.** The rectangular oblique case uses (2x + z) mod 192 on a
96 × 192 grid. Length 96√5 times normal speed (5/16)·2/√5 over 48 gives
2,880 cells. Straight, oblique and tangential cases each use three dt values
and five common translations per unit time, (0,0), (7/16,0), (−1,−1),
(7/16,−3/8) and (0.1,0.2). All 45 integrated absolute errors were zero,
relative error zero where defined. No unexplained residual, repair, unspent
sweep or collision uplift. Pure shear has zero reference, so no relative
error is quoted. Whole 48-unit relative sweeps require exact counts.
After undoing released translation, plate and thickness errors were zero.
The largest age difference against dt=1 was 0.75 time unit from quantized
birth time. The bound is one coarse tick. At equal dt the oblique common
drift check also matched IDs removed, ages and trench exactly. Independent
cyclic reindexing of all state and spatial forcing matches every state and
trace array exactly, including variable slab thickness and corner crossings
on 80² and 80 × 160 grids. Accounted debits cannot spend a junction twice.

## Reading the run directory

- `plan.json`, `baseline/`, `replay.csv`, `legacy/`, `verified/`,
  `fixture-volumes.csv` and `final-tests.txt` contain the protocol, old
  source, counts, per-step raw CSVs, debited ID arrays, native volumes and
  tests. `sweep/` is the earlier 36-case matrix. `legacy/red.txt` shows
  five expected failures against the old code. `check-ledger/` and
  `check-csv/` contain partial development attempts, excluded from analysis.
  The first measured repaired continent after collision, double-counting
  part of its gain. The next hit differing old/new CSV columns. Both were
  corrected before reporting.
- `before/`, `after/`, `cluster/` and `matched/` contain per-seed NPZ
  arrays, history, settings, event logs, stocks, transitions and budgets.
  `volumes.csv` separates signed volume terms by crust type. Multiply
  thickness sums by cell area once. Continental stretching redistributes
  volume within its type. Collision return is the accepted part of input.
  The difference is rejected shortening, already included in the balance.
  Repair is measured before the collision increment. Per-type inventory
  checks use 0.001 m tolerance on billion-metre sums for floating reduction.
  `runtime.csv` gives individual times and maximum combined residuals.
- `coverage.csv` divides counts by all 262,144 cells. Dry means elevation
  strictly above datum. Marine is the largest wrapped four-connected
  component at or below datum, deepest minimum breaks area ties. Isolated
  means disconnected below datum with no hydrological interpretation.
  `intervals.csv` sums every one-step transition, including reversals.
  Plain origin_destination columns refer to fixed sites. Prefixed columns
  follow the same surviving ID to its arrival. Extension gain, accepted
  thickening, both, and unattributed are exclusive associations. Loss uses
  old status and birth uses new status. Do not add the site and ID ledgers.
- `initial.csv`, `geography.csv`, `means.csv` and `paired-*.png` use a
  separate fixed initial 70th elevation percentile to match dry area.
  The corrected physical hierarchy arrays are reused because the datum
  has no dynamical role. Clustered fragments sample closer to prior
  assemblies without changing the assembly size law. Plate sites and
  initial velocities match. Frozen ocean age proxies can differ with crust
  assignment. Split and velocity histories evolve freely. Dry components
  are eight-connected. Distances use periodic Euclidean cell centres to the
  nearest dry or below-datum cell respectively. Quantiles divide by width.
  Thresholds 16/32/48/64 are 3.125/6.25/9.375/12.5% of width. Small
  components have ≤256 cells. Peak densities use wrapped 64² windows,
  with nearshore defined as marine distance ≤8.
- `regional-*.png` marks original cuts. The first three columns share a
  translation. Pocket views are centered separately. At t=192 take the
  widest candidate from the maximum bottleneck search to water with ≥80%
  of peak marine clearance. Require diameter ≥11 and gateway ≤65% of
  diameter. Grow the connected core above gateway clearance by that radius,
  restricted to marine cells. Trace four-connected paths from the centre
  through each reachable rim group to broad water outside the footprint.
  `exits.npz` and `routes.json` retain masks and flat indices. Routes can
  merge. A rim group is not necessarily an independent passage.
- `patch.png`, `flux.png` and `profiles-*.png` have companion tables.
  Histories count sites over (96,192], without advecting these counts.
  Belt sections use principal axes of the largest wrapped component
  retaining ≥10 km of collision thickening. Profiles use nearest cells and
  distinguish total thickness, stored gain, current addition and relief.
