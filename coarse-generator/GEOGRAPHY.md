# M18 · Continental and plate geometry

Keep the original initializer and traction by default. For map review try
**both** experimental switches together. [Render one world](../docs/rendering-maps.md)
or open the local [decision memo](../runs/m18/decision.md) and the atlases for
[2026](../runs/m18/analysis/2026/atlas.png), [1103](../runs/m18/analysis/1103/atlas.png)
and [holdout 7351](../runs/m18/analysis/7351/atlas.png).

## What the switches change

- `--blocks` uses the same warped assembly sites, sizes, angles and background
  as the original. Paired broad roots support two to four curved, tapering
  belts. Smaller assemblies become trains of spaced roots. Each root uses
  wrapped distance. The new field orders the old buoyancy values before
  the crust threshold. This preserves the score distribution and the exact
  number of continental cells. Detail, inheritance and tectonic evolution
  still act in their original locations or on the new crust. No coastline
  is prescribed. At step zero `block_id` identifies the strongest root.
  Within continental crust, 1 to 5 denote shields, −1 to −5 their belts
  and −6 to −15 the smaller trains. Later attribution follows `crust_id`.
- `--weighted-plates` keeps all eight sites, their warp and the initial
  velocity commands. It subtracts a per-site weight from periodic squared
  distance. Area errors adjust weights towards a seeded permutation of
  geometrically spaced shares with a 4 to 1 range. Use the best nonempty
  iteration, retain each largest four-connected component and reassign
  detached cells from adjacent owners by weighted distance. The original
  ocean age ceiling follows predicted openings, so bathymetry and a few
  shoreline cells can differ immediately. Continental thickness, type and
  inherited provinces are identical to those with the same crust option.
  Both options use independent random draws after baseline site generation.

## Matched histories

Run from `coarse-generator/` in a fresh directory under `../runs`.

```bash
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
bash tests/geography_replay.sh ../runs/m18-replay
```

The script runs up to eight worlds concurrently. For a single comparison
use `bash tests/geography_run.sh ../runs/example both 2026`. Accepted names
are `original`, `blocks`, `plates` and `both`. The [plan](tests/geography_plan.md)
and [selection](tests/geography_selection.md) fix the two review seeds and
holdout. Each run uses the same M17 mild treatment, with traction, suspended
sediment, creep, facet sharing, channel confinement at 50 cells, valley width,
massif strength 0.5 and passive margins off. Half strength limits the
influence of the M17 highland lake issue. The comparison keeps the original
reference datum per seed and one surface update per step for 192 steps.
The baseline reproduced all review seed M17 mild checkpoints byte for byte.

## How to read the measurements

`analysis/<seed>/` contains maps and tables at steps 0, 24, 96 and 192.
Lengths and areas use native cells at both scales. One cell spans 2.6090625 km.
`means/` comes from rolling signed elevation two cells along each axis, then
averaging disjoint 4×4 blocks including negative depths. Recompute marine
connectivity from the blocks containing the designated ocean seeds.
The clean maps show height relative to datum. Use the numerical marine
field to identify connected water. All connectivity and distance checks wrap.

- `geometry.csv` ranks eight-connected positive land and reports dry and
  marine fractions. Interior is area at least 24 cells from water. Shallow
  area counts marine cells from 0 to 200 m deep. This includes slopes that
  can pass through the depth band without forming shelves.
- `chains.csv` groups marine-adjacent land components of 64–2048 cells by
  shortest periodic shore-centre distance. Link at 24 cells or less and
  require three members. Gap is mean nearest-member spacing in a group.
  Links can cross intervening land.
- `tips.csv` screens for projections, including some isthmuses. Start from
  dry cores with clearance at least 12 cells. Find four-connected dry
  regions beyond a 12-cell buffer that can reach a core, cover at least
  128 cells and extend to at least 36 cells from the nearest core. Reach
  excludes the buffer. Neck is the widest available bottleneck diameter
  from the broadest section at least 32 cells out to any core.
- `basins.csv` screens connected marine pockets. Compare local clearance
  with the best minimum clearance along four-connected routes to water
  having at least 80% of the world's maximum clearance. For each connected
  region of excess clearance, require a peak diameter of at least 20 cells
  and a passage at most 60% as wide. Clearance uses nearest opposite cell
  centre minus half a grid cell. `gateways.csv` retests each native centre
  at reduced scale. The deepest escape route can differ from the widest.
  A one-cell opening measures four native cells at reduced scale.
- `fate.csv` follows initial sites forward. `region.csv` and `projection.csv`
  follow the combined run's final largest group by membership then area,
  and longest projection, backwards. The orange overlays include all
  initial IDs, even oceanic ones. Feature tables restrict direct ancestry
  to initial continental IDs. Recycled or newly created IDs cannot establish
  this ancestry. `overlap.csv` measures area retaining the same classification
  after expanding the reduced labels with the inverse shift.
- `plates.csv`, `divergence.csv` and `histories.csv` report plate viability,
  departures from the original history and runtimes. `plate_effects.csv`
  pairs initial continental IDs with and without weighting for each crust
  treatment. It separates parcels assigned the same or a different initial
  plate. Changed status compares only IDs surviving in both histories.
  High means at least 1 km recorded uplift. Stretched means positive extension.

## Result

Final grouped island counts after 4×4 averaging were 0/0/0 for the original,
3/3/3 for blocks, 0/0/3 for weighting and **5/7/3 for both**, in seed order
2026/1103/7351. Blocks supply the fragments. Weighting changes which survive
and collide. With both switches the broad interior lost 26% and 25% on the
review seeds and grew 62% on the holdout. Large connected starts, repeated
fragment spacing and inconsistent gains in restricted seas warrant map
review. The shallow area declined strongly in every history.
