# M20 experiment and measurements

All worlds use the M18 blocks and weighted plates, traction, M17 mild
surface and 0.5 massifs, six-step volcanic construction and one surface
pass per tectonic step. M14 stays off. Each seed's fixed level comes from
the original initializer before variants. All 192 steps use 512² cells
on a square torus of side 1,335,840 blocks. See the run script and each
config for exact arguments. A cell-metre is one cell's area times a metre
of thickness. These are model units with no density conversion.

## Experiments

- **baseline** replays M19 tau6. The two review replays matched archived
  checkpoints, crust and volcanic ledgers and final images byte for byte.
- **front** fits a local plane using periodic contacts within eight cells
  (Gaussian σ 3). Neighbours must share the ordered plate pair and normals
  within 60°. Project to the local mean along the new normal with a 0.8
  cell cap. Add a bounded 2.15-cell displacement using tanh of a standardized
  wrapped field (σ 8). Keep signed offsets of −3 for trench and +10 for
  the overriding arc or continental belt. The same plate and substrate
  masks still clip the ribbons. Geometry affects relief only. It does
  not change slab selection or represent dynamic rollback.
- **setback** uses the same fit with a −1.4 cell bias plus a 2.25-cell sine
  displacement driven by the sum of two standardized fields (σ 8 and 4.5,
  each scaled by 0.65). Fields are sampled at fixed site IDs. Motion can
  bring contacts through different parts of this stationary pattern.
- **islands** adds centres to front. **centres** adds them to setback.
  At oceanic fronts only, widen the feeding zone from σ 2.4 to 3.8 cells,
  scale the local target by 1.65 up to the old 5600 m ceiling and multiply
  by clip(0.5 + 1.4 × (fabric − threshold), 0, 1). Fabric is a standardized
  periodic σ 4.5 field sampled at the crust parcel's birth site. Repeated
  births at a site share the fabric. Thresholds are 0.28 and 0.16 in the
  two trials. The field travels with the parcel. The unchanged M19 ledger
  adds only incremental construction, erodes the stock and retires losses.
  The wider target and gaps jointly change delivery. Match gross input
  empirically and report the mismatch. No global rescaling.
- **shelf** uses only the control plus extra settling. M18 lost shallow
  water while the M19 upper slope had sparse sediment and large suspended
  exports. Earlier thermal support alone had limited effect. Let remaining
  mouth export diffuse for 36 moves, sending 1/5 per wet cardinal face
  and reflecting at land. Every six moves settle up to 25%, tapering from
  full efficiency at 600 m to zero at 1400 m depth. Leave 60 m of room.
  Register gross capture on the normal sediment ledger, export the rest.
  **combined** adds that mechanism to centres. No change to the sea level.

## Reading the data

- Trench metrics use the instantaneous negative contribution alone.
  Follow strict transverse maxima deeper than 1 km on both axes and
  diagonals. Count the union of runs ≥10 cells. This misses ties and
  includes straight stretches of curved margins. The fixture compares
  log-quadratic subcell peaks. Subtraction from saved beds leaves history,
  erosion and volcanic stock intact.
- Label dry areas above datum with eight neighbours. Require a face next
  to connected marine water. Continental fragments contain continental
  crust and have 64–2048 cells. Volcanic islands are entirely oceanic with
  at least one cell raised above datum by surviving stock at fixed cut and
  sediment. Old cells have ≥1 km stock and ≥12 quiet steps. Banks count
  submerged oceanic cells with ≥1 km stock within 500 m of sea level.
  Span is the longest side of the smallest wrapped bounding box.
- Link fragments and volcanic islands ≥4 cells by shore-centre distances
  ≤24 cells. Groups have at least three members. Nearest spacing averages
  each member's shortest gap. Roll signed beds by all 16 (z,x) offsets
  before averaging 4×4 blocks. Count overlapping dry components, allowing
  one hit per original island and one per reduced body in a group. A
  shared footprint can indicate a merger. The stricter separate count
  requires a hit unique to that island among all native dry components.
  These are footprint screens, not calibrated model fidelity tests.
- Marine water uses four neighbours from the designated site. Gates
  compare reference pocket anchors at each time. IDs are local to that
  time. Width and depth are independent best bottlenecks to broad sea.
  Width uses native cell units and depth metres. Only final gates have
  phase tests. The independent 2026 passage check measures connectivity
  to the largest water component when the designated site gets stranded.
- Shallow means connected water to 200 m depth. Gentle requires a 5×5
  bed range ≤100 m. Platform centres also require every sample in that
  window to be shallow. Width is the maximum inscribed diameter of the
  shallow band with half a cell removed at either edge. Profiles follow
  one initial parcel near the densest gains or losses of platform centres.
- Grooves use the M17 axial six-cell, 30 m net-cut test. High lakes are
  lake cells on the matched control's tectonic bed above 2 km and inland
  across a 21-cell window. Major routes use primary destinations with
  ≥200 runoff units. Mouth tables also propagate fractional runoff
  upstream, including loss. Shared runoff sums per-source minima.
