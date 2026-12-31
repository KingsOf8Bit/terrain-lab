# Continental material and geographic range at 192 units

[Review memo](../runs/m11/decision.md) · [Original panels](../runs/m11/prior.png) · [Stocks](../runs/m11/stocks.png) · [Early map](../runs/m11/early.png) · [Paired cuts](../runs/m11/compare.png)

## Scope and controls

This continues the interrupted M11 investigation. The existing source archive,
M10 manifest, fixture matrix, daily fields and first three passive replays were
already in place. The archive matches the current solver. No production changes.
The source panels here were PNGs. I used the CSV, JSON and NPZ behind them.
The [plan](../runs/m11/plan.json) references M10, including the unmodified
[2026 history](../runs/m10/after/2026/history.json). Each history specifies
velocities after t for the next step. Turns every 24 units, damage checks every
six, dt 1, eight initial plates, splitting enabled, structured shortening,
extension, subduction, arcs and event relief. All measurements use wrapped
(z,x) arrays, 512² cells at 2609.0625 blocks per cell. Tables below use
**million summed metres** for volumes. Multiply by 10⁶ × 6,807,207.12890625
to obtain m·block². No density model.

The corrected [fixture](../runs/m11/fixture/results.csv) matches the archived
45 cases excluding runtime. Over 48 units, dt 1, ½ and ¼ debit 1,440 columns
straight, 2,880 oblique and zero in shear even with drift. The legacy drifting
straight debits were 1,728 / 2,592 / 3,168. In the [full runs](../runs/m10/coverage.csv)
the original → corrected marine endpoints in percent were 82.069 → 82.057,
86.758 → 86.772 and 84.009 → 84.070 for 2026, 137 and 61. The corresponding
[mean absolute elevation changes](../runs/m10/differences.csv) were 18, 25
and 181 m. Seed 61 changes its next command at 102. The M10 control suppressing
further splits after 96 reduces its marine difference to 0.004 percentage
points. The slab correction addresses a different error. In corrected 2026
there are still 622 unfulfilled slab requests and 763 unsupported ocean
losses. Unfulfilled requests do not debit the volume ledger.

## Three views of loss

**1. Fixed sites.** The original initial draws give fixed datums −152.063,
+606.955 and +618.822 m respectively. Dry means strictly above datum.
Marine means the largest four-connected wet body. The remaining wet cells
are enclosed. These are connectivity measurements, with no drainage model.

| 2026 | Dry cells | Marine | Enclosed | Continental cells | All crust | Oceanic | Labeled continental | Original continental | Original IDs on continent |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 99,813 | 162,078 | 253 | 116,336 | 5229.95 | 1025.96 | 4203.99 | 4203.99 | 116,336 |
| 24 | 90,375 | 171,599 | 170 | 109,171 | 5207.75 | 1080.94 | 4126.81 | 4117.63 | 105,338 |
| 96 | 68,948 | 192,960 | 236 | 83,424 | 4686.76 | 1281.20 | 3405.56 | 3371.76 | 77,464 |
| 192 | 47,009 | 215,107 | 28 | 56,726 | 3802.55 | 1432.30 | 2370.25 | 2316.74 | 50,813 |

[Checkpoint data](../runs/m11/checkpoints.csv) · [Interval ledgers](../runs/m11/intervals.csv) · [Daily transitions](../runs/m11/2026/flows.csv)

Over 192 steps, 406,370 dry sites went wet and 353,566 went dry, including
repeat crossings and advection. Direct dry → marine minus reverse gave
393,731 − 337,927. Already wet sites gained 5,253 connections and lost
8,028. Net marine gain was 53,029, net dry loss 52,804. A change in the
connectivity of wet cells cannot itself change dry area.

**2. Occupied area.** The exact continental count balance was −70,806
collision losers +9,809 stretched cells +2,550 repairs −1,163 numerical
deletions = −59,610. A successful transfer of all the rock out of a losing
column still costs a cell of footprint. Continental columns
thickened on average from 36.1 to 41.8 km (stock divided by all current
continental columns). The number of wet continental cells actually fell
from 16,523 to 10,614. Dry oceanic cells rose from zero to 897.

Tracking IDs one update at a time, dry retirements were 66,164 collisions,
4,545 subductions, 1,572 numerical deletions and four unsupported losses.
Dry starts added 1,714 spreading, six breakup, 2,613 repair and 2,246 split
IDs. Surviving IDs gained 12,902 dry cells net. Grouped by their local
updates, thinning alone gave −4,399, thickening alone +11,313, both −1,723,
neither +7,711. These are associations. A separate exact decomposition
compares the change in dry indicators on the same survivors at successive
elevation stages. Their own unsmoothed columns gave +3,758, the change in
the contribution of neighboring support added 13,928 and transient relief
subtracted 4,784. In the neither group these terms are 0, +12,269 and
−4,558. Attribution of threshold interactions depends on this order.
[Dry cohorts and stage differences](../runs/m11/dry-summary.csv)

**3. Volume and ancestry.** The old plot sums thickness wherever the
*current* type is continental. It retains 56.38%, versus 48.76% of area
and 47.10% of dry cells. Original rock retains 55.11%. The difference in
volume is 53.51 of remaining repair-derived material.

| Seed | Initial | Gross collision input → returned | Rejected, all | Continental copies − numerical losses | Original rejected | Original deleted numerically | Original left | Labeled left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2026 | 4203.99 | 3577.72 → 1682.45 | 1895.27 | 108.61 − 47.07 | 1846.52 | 40.72 | 2316.74 | 2370.25 |
| 137 | 4264.61 | 4145.94 → 1970.94 | 2174.99 | 97.59 − 37.86 | 2140.66 | 33.70 | 2090.25 | 2149.35 |
| 61 | 4188.55 | 3243.99 → 1622.80 | 1621.20 | 137.50 − 47.39 | 1568.11 | 38.91 | 2581.54 | 2657.46 |

Summed inputs may cross a boundary several times. Original 2026 material
offered 3495.72 and received 1649.19. Lost original rock went to rejection
(97.84%, 98.45%, 97.58% of original losses by seed) and numerical deletion.
No continental subduction or in-place conversion to ocean was found. The
rejected amount leaves the model without a specified physical destination.
Oceanic 2026 volume changed by +2360.48 births −1974.43 physical subduction
−5.29 unsupported +82.47 copies −56.88 numerical deletion. Physical recycling
is substantial. It does not consume the continental tag. Across 576 updates
maximum absolute closure errors were below 0.000002 summed m for total,
original and inland inventories. No material-sized residual remains.

Of the 3707.86 initially dry continental volume in 2026, 1924.37 ended dry,
121.60 marine, 0.04 enclosed, 1627.25 rejected and 34.60 numerically deleted.
Another 159.18 originally wet ended dry. Thus 44.82% of the initially exposed
rock left the modeled crust and 3.28% ended submerged. Wet survivors of
initially dry rock on 137 and 61 totaled 125.48 and 139.24, against losses
of 1323.01 and 925.13. These are endpoints, independent of trips across datum.

### What the passive accounting means

[Replay](tests/stock_replay.py) runs the unmodified update while observing
its actual weights and acceptance ratios. A tag is an amount of column
thickness. At each split it divides with the donor by 1 + demand. The
remaining share follows its ID or enters its loss category. For collisions
the observer sends the tagged load through the same two kernels, proportions
accepted on both passes and recipient fields. In a separate [dry replay](tests/stock_dry.py)
the second tag starts only on initially exposed continental cells. Both runs
reproduce the same original tag at all checkpoints. A complex array packs
two independent real ledgers. No complex values enter the solver.

This is a proportional sharing convention for mixed **continental**
contributions. The state has one type, ID, province, age and owner per
column. No explicit composition or ordering of layers survives. A repair
inherits properties but adds volume without debiting a donor, so the copy
starts with zero original tag. Tagging the copy as well would double-count
ancestry. Overlap transfers can spread tags across owners without preserving
a named source. Ownership changes on surviving IDs (22,318 for 2026)
redistribute no thickness. Their post-transfer columns carry 26.83 of
original rock summed over events. These are gross observations. Full
donor-to-owner histories and physical fates outside the model remain unknown.

[Turn windows](../runs/m11/turns.csv) cover the first one or six updates
after each of seven turns. The first updates occupy 3.65% of the run yet
contain 1,064 / 14,177 fills and 661 / 9,250 numerical removals in 2026.
They add 23.58 and remove 7.85 across crust types, versus +191.07 and
−103.96 for the full run. Original deletion during those seven steps
is 3.12, rising to 11.51 across the seven six-step windows. The corresponding
one-step amounts on 137 and 61 are 2.56 and 4.10. These spikes matter
locally. Integrated continental numerical volume is positive on every seed.
The windows do not measure indirect effects on future contacts or splits.

## Before, during and after

[Loss panels](../runs/m11/events.png) · [Values](../runs/m11/events.csv) · [Individual collisions](../runs/m11/2026/single.csv)

* **Submergence and connection.** At (29,436) ID 15284 starts at +961 m.
  At t=1 ID 14773 occupies the site at −169 m. ID 15284 moves to (30,435),
  thins from 38,861 to 30,226 m while supplying split requests, and reaches
  −159 m after neighborhood support, with zero arc, trench or belt. Both
  are enclosed below −152 m. At t=4 ID 15284 is at −1598 m. At t=5 it is
  at −1691 m and joins the largest wet body. That update connects 1,069
  previously enclosed sites. The water classification changes after the
  initial crossing.
* **Rupture.** At (36,421) stretched ID 805285 reaches 19,923 m and log
  stretch 0.69985 at t=3. With no arrival, t=4 creates age-zero 7,998 m
  oceanic floor there. The continental ID survives at (37,420) with
  15,786 m after sharing and 40 m of new thickening included. It continues
  to (38,419) at t=5. Split transfers of original rock sum to 245.82.
  All 1,776 former occupants at breakup sites in 2026 survived that
  update, carrying 26.52 after sharing. All 2,404 on 61 did too. On 137
  there were 2,514 survivors, one separate collision and two numerical
  deletions. Those debits are included once in their respective ledgers.
* **Shortening.** At t=120 dry ID 44364 at (182,236) and ID 118410 at
  (183,234) head for (183,235). At 121 the latter wins. Of 58,387 m
  arriving from the loser only 165 m are placed across 127 cells, leaving
  58,222 m unplaced. The source site remains dry with another ID.
  At 122 even the winner has retired. The [allocation raster](../runs/m11/2026/event-121.npz)
  isolates this load at the observed sharing ratios. Each sample is near
  median retention for two-arrival collisions that day. At 24 the sampled
  event placed 60,743 of 61,430 m. At 96 and 169 it placed 994 of 58,035
  and 4,232 of 58,024. Total rejection in steps 1–24, 25–96 and 97–192
  was 76.56, 742.69 and 1076.02.

The [documented](README.md) relative gain limit of 55% and absolute ceiling
of 65 km, soft acceptance and a second offer inside the loaded footprint
agree with the structured code. The old extension-only budget description
omits later numerical repairs. In this configuration those add both cells
and volume. The [straight strip](../runs/m11/strip.csv) reproduces rejection
with 320 × 24 cells, 38 km initial continent, +1 versus stationary x motion,
48 updates, no repair and an ocean opening opposite. At step 9 cumulative
loss is 0.012 summed m. At 48, 21.21 million m has been rejected while
33.11 million m capacity remains elsewhere. Adding a passive store closes
the original stock exactly but the continental area still loses 24 cells
per update. On 2026 even filling every final continental column to 65 km
would hold only 3687.19 versus 4203.99 initially. Available structured
room is just 541.48. A wider offer alone cannot guarantee conservation.

## A diagonal left by an interrupted ridge

[Overview](../runs/m11/atlas.png) · [Moving window](../runs/m11/facet.png) · [Daily trace](../runs/m11/offshore.csv) · [Restart controls](../runs/m11/facet-controls.csv) · [Edge samples](../runs/m11/edge.csv)

At t=192 the west and east samples (440,131–132) are 51 cells offshore.
The west sample was born at (0,203) at 96. A diagonal contact was already
present. During updates 97–120 both owners 5 and 2 translated (−1,0) in
(x,z). The gap in their production ages records a pause in separation.

| Time | West coordinate | Owners | Ages | Thickness m | Elevations m |
|---|---|---|---|---|---|
| 120 | (0,179) | 5 / 2 | 24 / 38 | 6012 / 6675 | −3340 / −3261 |
| 121 | (511,178) | 5 / 5 | 25 / 0 | 6012 / 8021 | −2876 / −2664 |
| 125 | (507,174) | 5 / 5 | 29 / 4 | 6012 / 8021 | −2882 / −2478 |
| 192 | (440,131) | 5 / 5 | 96 / 71 | 6012 / 8021 | −4082 / −3779 |

The right column before 121 is the old neighbor. From 121 both IDs persist.
The new commands (−1,−1) and (−1,+1) left zero arrivals at (511,179).
The opening test passed. The gap inherited local owner 5. Spreading assigned
age zero and sampled the moving ridge field at (z+t,x−t) modulo the periods.
The old and new births therefore sampled (96,107) and (120,58). No repair,
collision or slab relief created the pair. The material contrast forms at
birth and advects away from the still moving boundary. At 192 the common
−4800 m reference cancels. The supported thermal term contributes +70.22 m
eastward and thickness +232.88 m. Trench, belt and arc contribute zero.
Across 104 west-east pairs on plate 5 with these two spreading dates, 102
are at least 32 cells offshore. All match the sampled ridge thicknesses
exactly. The example is the largest positive jump in this set. Median
signed jump is +120.4 m, with some reversals.

Restarting at 96 and branching for update 121 reproduces the recorded
IDs and daily elevation. Shifting state and spatial forcing by (71,83)
in (z,x) gives exactly shifted fields. Holding pre-turn commands leaves
one arrival on the east side and no new floor. Setting ridge supply to the
west column thickness for that update preserves the age jump and changes
the 211.48 m height step to 101.04 m. This is a one-step sensitivity
control. Neighboring births also change. The long straight geometry is
consistent with rigid translation, integer directions and the rule keeping
the old site owner in a vacancy. Its origin as a long straight contact
and sensitivity to finer remapping are less certain than the timing of
the new age and thickness contrast.

A [second band](../runs/m11/band.png) near the daughter plates shows why an
age edge need not create a visible step. At (430,216–217) the western ID
was born on plate 8 at 120, passed to 11 at 156 and bordered 6 at 168.
A new opening on 169 puts a zero-age neighbor next to 49-unit floor.
At 192 the +319 m thermal difference and −314 m thickness contribution
nearly cancel. Neither ID was a repair. This checks one part of the banded
region. It does not explain every tooth. The earlier [edge screen](../runs/m10/patch.csv)
required ≥40 age units **and** ≥500 m and thus missed the main diagonal.
It found 746 z and 697 x edges, 63–69% changing plate and 11–19% touching
repair-born floor. Old site counts span 97–192 and can describe a different
parcel. Neither that association nor these two histories establish a single
cause for all facets. No evidence links rejected continental load to either
birth event.

## The loss of inland distance starts immediately

[First step](../runs/m11/first-step.csv) · [Early progression](../runs/m11/early.csv) · [Interior fate](../runs/m11/interior.csv) · [Full geography](../runs/m11/geography.csv) · [Means](../runs/m11/means.csv)

The second comparison uses each initial elevation's 70th percentile, fixed
thereafter. This differs from the first audit's initial marine draw. The
archived layout histories start with equal owners and velocities. The
first different next commands are at 66, 126 and 126 for 2026, 137 and 61.
The evolved comparison includes endogenous divergence. All initial and
evolved land ranks, dry shares and the original 32/48 measures were checked
against M10. Land components use eight neighbors. Distances are periodic
Euclidean center distances to any wet cell from land or any dry cell from
the marine component. Quantiles are fractions of world width. Thresholds
8, 16, 32, 48 and 64 represent 1/64, 1/32, 1/16, 3/32 and 1/8 of the width.
Every threshold has both a conditional fraction and a world fraction.

At t=1 on 2026 hierarchy the dry count **increases** from 78,643 to 79,553.
Yet inland ≥32 drops from 11,475 to 4,146. The initial deep IDs divide into
47 retired, 312 wet, 7,353 still dry near water and 3,763 still deep.
For 7,291 of those 7,353 the only wet neighbors within 32 are extended
continental rock. Across all six maps this exclusive share is above 99%.
There is no rupture yet. The proximity columns encode presence within
strictly less than 32 cells by bit sum (1 wet stretched continent, 2 wet
spreading or breakup floor, 4 other wet terrain). This measures exposure
to a wet class, not a simulation with the process switched off.

Distance to marine water alone leaves 10,283 dry cells deep on step one
versus 11,673 initially. Small enclosed depressions have a large influence
early. By t=24, 98.57% of the original interior volume survives, yet only
88.64 of 455.21 is deep. At 192, 359.96 survives, 323.92 is dry at the
matched datum and just 14.36 is deep. The 137 and 61 original interior
volumes retain 50.33% and 66.50%, with 0 and 14.36 deep. For the six final
maps even the marine-only measure leaves only 0.28% and 0.23% of the world
deep on average by layout.

| Three-seed means | Dry % world | ≥32 inland % dry / world | ≥48 offshore % marine / world | Largest % dry |
|---|---:|---:|---:|---:|
| Hierarchy start | 30.00 | 12.62 / 3.78 | 3.29 / 2.30 | 41.73 |
| Clustered start | 30.00 | 12.31 / 3.69 | 13.41 / 9.38 | 41.90 |
| Hierarchy end | 15.69 | 0.87 / 0.15 | 18.70 / 15.76 | 29.87 |
| Clustered end | 16.13 | 0.86 / 0.15 | 21.73 / 18.14 | 32.68 |
| Hierarchy end, diagnostic only | 30.00 | 2.84 / 0.85 | 2.55 / 1.77 | 40.37 |
| Clustered end, diagnostic only | 30.00 | 3.60 / 1.08 | 2.66 / 1.86 | 45.16 |

The last two rows rethreshold saved elevations to the final 70th percentile.
This exposes oceanic crust covering 8.70% and 8.16% of the world at mean
datums −2572 and −2524 m. Coverage strongly affects the impression of
open sea. Recovering the dry count or a high largest-component rank still
leaves long narrow bodies. No fixed final map has dry cells ≥48 inland.
Initially that share was already just 2.27% and 2.14% of dry land.
Clustering changes initial open water substantially but helps neither
initial interior measure. Both initialization and evolution matter.

At the alternate cuts, [2026](../runs/m11/cuts-2026.png) shows a large
central starting body split into several coasts with broad open water.
[137](../runs/m11/cuts-137.png) retains narrow hooked uplands and no deep
land in either fixed final map. [61](../runs/m11/cuts-61.png) has larger
dry fractions but the clustered run has only 0.48% of land ≥32 inland,
versus 1.38% for hierarchy. The final diagnostic column highlights how
deeply the datum must fall to connect some of these shapes.

### Candidate seas and uplands

[Wrapped basin panels](../runs/m11/basins.png) · [Depth and all-path tests](../runs/m11/basins.csv)

For the largest width candidate on each fixed final map, use the connected
core above its escape clearance and the archived broad-water references.
Starting at the deepest core point, find the greatest possible minimum
depth along any four-connected route out. Flood the floor strictly deeper
than that sill and compare with the pocket. Separately give each wet face
unit capacity and find the minimum number of faces whose closure separates
the entire core from the references. Repeat using only routes deeper than
2 and 4 km. These are aggregate edge capacities, not counts of independent
straits or estimates of water flux. A cut can surround a terminal. The
reference choice and trench depths can influence the result.

Clustered 137 has a plausible basin. Its 4,362 m sill isolates a deeper
13,221-cell floor with 11,951 cells inside the candidate, covering 3,677 of
3,745 core cells. But separating the core takes 244 wet faces, still 154
below 2 km and 40 below 4 km, compared with a 100-cell characteristic
interior width. The map shows multiple open sides. Clustered 2026 needs
only 44 faces, but 39 extend below 2 km and just 1,751 of the 30,708 cells
below the sill lie inside the candidate. Hierarchy 61 has a deep region
extending beyond its footprint, and clustered 61's minimum cut surrounds
the distant references. No strong evidence of both a locally distinct
floor and tightly limited communication in this sample.

In the [selected belts](../runs/m10/belts.csv), median retained gains
are 20.0–21.0 km, 88–91% of cells within a metre of capacity, only 0–4.25%
gaining ≥100 m in the last update. The profile samples match the raw
arrays. Dry cells retaining ≥10 km gain cover 11.01% of the world at 96
and 9.15% at 192 in hierarchy. Other dry land falls from 10.45% to 6.54%.
The highlands gain relative prominence even while shrinking. Saturation
and broad support also plausibly explain some flatness within the belts.
No uplift changes were tested.

## Reproduction and limits

Run from `coarse-generator/` with the locked environment. The
[commands](../runs/m11/commands.sh) consolidate the completed stages,
including the original interrupted work. The runner takes a fresh path,
uses the M10 reference and verifies the M11 source archive. Individual
analysis stages default to M11. The runner was syntax checked. The stages
were run individually, including the second full seed-2026 replay and
all three dry-origin replays. The 2026 checkpoint arrays, event history
and commands matched M10 and all three CSV ledgers matched the first M11
pass byte for byte. Daily trace elevations and thicknesses are float32,
with components checked within 0.002 m. Checkpoints and budgets use full
precision. Code and tests remain under `coarse-generator/tests/stock*` and
`test_stock.py`. Artifacts stay in the ignored runs directory.

```sh
export UV_CACHE_DIR=/tmp/terrain-lab-uv MPLCONFIGDIR=/tmp/terrain-lab-mpl OPENBLAS_NUM_THREADS=1
uv run --no-sync pytest -q --tb=short
bash tests/stock_run.sh ../runs/m11-repeat
```

[Tests](../runs/m11/tests.txt) · [Rectangular smoke metadata](../runs/m11/smoke/metadata.json) · [Smoke map](../runs/m11/smoke/evolution.png)

The evidence supports two separate prototypes, pending review. Test a
bounded store of unplaced shortening advected with the receiver against
transfer to wider eligible flanks in the straight strip, with the same
inflow, cap and ocean recycling. Record storage, delayed return or explicit
export, support width and plateau saturation. Test a stopped opening and
a sustained opening crossing the same continental core with equal early
displacement. Compare the current immediate local donor rule with spreading
early strain over a wider region before localization. Preserve volume and
the possibility of real breakup. Measure the two inland distances,
submerged tags and actual rupture time. Keep the sustained turn schedule
and reorganization for subsequent matched world tests. Neither experiment
can be judged solely on final dry coverage.
