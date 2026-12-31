# M16 • wrapped drainage and surface evolution

M13 traction stays the review default. M14 margins and all surface processes
are optional. See [M16 map review](../runs/m16/decision.md) and the [M15 comparison](../runs/m15/decision.md). Commands run from
`coarse-generator/` with the locked environment and fresh output paths.

```bash
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
uv run --no-sync python -m coarse_world.drainage ../runs/m13/traction/2026 --step 192 --out ../runs/frozen-2026.npz
uv run --no-sync python -m coarse_world.review --seed 2026 --traction --drainage --surface --suspended --creep --out ../runs/surface-2026
uv run --no-sync pytest -q --tb=short
bash tests/surface_run.sh ../runs/m16-replay
```

The standalone command reads a saved checkpoint without replay. On review,
`--drainage` exports routing on completed snapshots. `--surface` evolves
terrain from step zero with internal routing, independently of diagnostic
export. `--surface-substeps 2` rebuilds the network twice per tectonic unit.
The full batch uses the M15 saved runs, source snapshot and checksum manifest. Compare t192
PNGs using the [rendering guide](../docs/rendering-maps.md).

## Water

* Use the fixed review datum. The reference seed is the deepest cell in
  the largest wrapped four-connected wet body on that step's **bare**
  tectonic terrain. Flood from that cell on the actual surface. A dry
  seed contributes nothing. The routing API accepts any boolean seed mask.
  The designation can jump when main seas exchange rank. Four-connected
  water is consistent with M13, so two wet cells touching only diagonally
  cannot leak across a dry sill.
* Steepest descent uses D8 with diagonal length √2 and marine head at
  datum. Equal slopes use fixed compass order. Rings advance across flats
  from lower exits. Use the deepest pit for a merged pool. Break remaining
  ties relative to the marine seed. With several seeds or none, use a
  unique minimum, maximum or lexicographic ordering of periodic rows.
  In exact translational symmetry a unique physical site cannot be inferred.
  Pass a co-moving `origin=(z,x)` to `route` for those tests. As in M15,
  if separate seas tie in both size and minimum height, explicitly designate
  the reference sea to avoid a component-label tie.
* Collapse raw catchments to pits or marine drains. Rank all inter-catchment
  links by the higher endpoint, then length, lower endpoint and unordered
  origin-relative cell IDs. Each inland pool proposes its lowest pass. Global edge ordering
  limits cycles to mutual minima. Accumulate supply along the acyclic
  branches. Merge mutual partners when combined supply can sustain both
  at their common sill, then recompute the proposals. Otherwise only the
  surplus partner can pour into the other. Reverse the pit-to-pass paths
  through the merged spanning tree to get one acyclic network. These links
  describe lake transfers, not uphill erosion. The master bed is unchanged.
* This is a steady-state area balance. Every nonmarine cell including lake
  surface supplies one runoff unit. Evaporation plus seepage consumes six
  per inundated cell below the sill. Positive excess alone crosses a pass.
  A terminal pool consumes its full inflow, with stage estimated from the
  corresponding height quantile. Fractional shore cells and tied heights
  can therefore have zero displayed depth. No water volume persists across
  steps. A completely oceanless world can end in a pool with no pass.

## Material

Model time is the existing tectonic clock. Coefficients are experimental,
without a calibration to years. Cell pitch in blocks is treated as metres.
Each tectonic advance transports two independent surface arrays, cumulative
rock cut and erodible sediment cover, by actual surviving source-to-target
pairs. Verify crust IDs on arrival. New floor, split samples and repairs
start bare. Retired sediment leaves the tracked inventory. No copies,
rebounds, feedback on crust thickness, or additional elevation filtering.
Use tectonic elevation (including optional margins) minus cut plus cover.
Incision consumes old cover first. Recompute routing before each surface
interval, flood again afterward, and recompute snapshot diagnostics on the
result. Half steps split surface time at fixed post-motion rock. They do
not refine tectonic transport.

* Implicit stream power uses slope exponent one and square root of effective
  drainage area. Sweep downstream to upstream. With c = K Δt √Q / link
  length in cells, lower by c/(1+c) of the positive drop to the updated
  receiver or water surface. Q is runoff less loss. K is .006 per model
  unit, multiplied by .6 in cores and 1.4 in inherited belts. No incision
  of submerged beds. Sediment then flows down the graph.
* The split trial settles a fraction .22/(1+slope/.003) on reaches, bounded
  by the lowest incoming head. Trap 85% at overflowing lakes, all at closed
  sinks, limited to lake accommodation. Mix by available depth. A subcell
  closed lake uses the next higher bed or sill. All cells at its minimum
  share that accommodation and skip in-channel settling. Book unplaced closed excess
  separately. At marine outlets a conservative lazy random walk mixes
  discharge-delivered sediment for three cells of travel at most. Blocked
  shares stay put. Retain 45% up to datum + 2 m, allowing emergence only
  with sufficient supply. The remainder leaves offshore.
* `--suspended` tests a package of changes. Use the incision solution as a
  downstream predictor. Solve local erosion E and settling D together.
  With β = c/(1+c) on actively eroding reaches, E = E₀ + βD.
  D = λ(incoming + E − D), where λ is the split settling fraction divided
  by √Q (channel width scales as √Q). Limit net aggradation by tributary
  head. This is a local implicit correction, with no global backwater solve.
  Lake settling competes with flushing in proportion to 6 × flooded area
  versus outflow. Marine mixing takes twelve steps with 20% retention.
  The comparison cannot identify individual parameter effects.
* `--creep` adds simultaneous conservative hillslope flux proportional to
  downhill head difference, using a nine-point stencil with axial weight
  4/6 and diagonal 1/6. Diffusivity is 54,000 m² per model unit. Submerged
  cells receive material but supply none. Stability is checked against
  pitch and timestep. This is additional gross mobilization and deposition.
* `--area-settling` is a separate trial. It spreads trapped sediment evenly
  over wetted cells, limiting thickness by water depth and redistributing
  unused shares within the same pool. Neither the trap law nor total
  available space changes. Without this flag, deposition scales with depth.

## Reading the outputs

Fields use (z,x). Flat indices are z × Nx + x. Receiver self-links are
terminals. `outlet` gives the actual terminal, `basin` the local merged
pool catchment (−1 for direct marine drainage). `spill_m` and `spill_to`
on the inner bank describe the potential pass and outer neighbor, with
NaN and −1 elsewhere. `runoff` is incoming accumulation before local
`loss`. `overflow` is released flow on active passes. `marine` and
`lake_depth_m` distinguish connectivity and estimated inland water.
The guide's clean maps and `depth_m` depict datum-relative height only.

With both switches enabled, post-initial checkpoints include
`marine_before` after rock transport and before surface work.
`mean_discharge`, `mean_mouth` and `mean_overflow` average the flow
after basin losses, marine deliveries and active spill releases used
by the equal substeps of this one tectonic interval. The ordinary
`runoff`, `marine` and `overflow` arrays describe a fresh solve on the
completed bed. A large final mouth could have received little sediment.

`erosion_m` and `deposition_m` sum the last tectonic step's surface passes.
`cut_m` and `sediment_m` are surviving history, referenced to `tectonic_m`.
In surface.csv, material quantities sum metres over equal cells. Multiply
by pitch² for m³ at equal bulk density. Mobilized = deposited + offshore
+ unresolved. Closing stock = opening stock − retired − recycled +
deposited. Creep is included on both sides. Flooding and isolation count
immediate changes at fixed rock within each interval. The separate paired
comparison includes all inherited offsets. Major reaches carry ≥200 units
outside submerged cells. Match transported IDs and receiver IDs, testing
rises over 1 m. On substep zero compare the initial routes of consecutive
tectonic intervals. Compare full net lowering with full uplift. The first
row also reports `interval_isolated` and `interval_flooded` between the
initial and final surfaces. Other substeps have zeroes in these interval
columns. Individual `isolated` and `flooded` counts still apply per pass. Timing
columns are elapsed seconds, with diagnostic rerouting in history.json.

[Replay scripts](tests/surface_run.sh) generate controlled outputs,
checkpoint arrays, clean maps and comparative tables. Pairs use common
nonmarine sites. Nearby counts major-mouth catchment cells still reaching
a marine outlet within five wrapped cells of their prior mouth. Changed
spill compares active status on cells in both basin masks. Changed sink
compares final marine versus inland destinations. Gateway anchors come
from the existing water metrics on frozen terrain. Compute independent
widest and deepest four-connected paths from each anchor to the same
broad-water source region. Width uses twice clearance minus one cell.
The two optima can follow different routes. Grooves flag nonmarine cells
in axial runs of at least six with >30 m more net lowering than both
transverse neighbors. They can include real channels.
