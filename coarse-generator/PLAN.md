# Standalone coarse world plan

Each milestone has a review gate. Keep arrays in (z, x) order, use square
cells, and test both square and rectangular periods. Save a seed, configuration,
numeric fields and diagnostic views together for every review. The current
implementation stops at long-horizon validation of gate 6. See [the decision memo](HORIZON.md).

1. **Geometry and data path.** Exercise a seeded CLI on a periodic test
   surface. Export floating elevations, sea datum, depth and grid metadata.
   Inspect both cuts and their crossing. Check modulo indexing, shortest
   displacements, diagonal neighbors, independent dimensions, exact replay
   and numeric round trips.
2. **Controlled spreading.** Prescribe two velocities, transport labeled
   crust, fill ridge openings with new ocean floor, and account explicitly
   for material leaving the experiment on the opposite side. Derive depth
   from age. Verify parcel histories, mass balance in cells, corner crossings
   and invariance under relocation of the cuts. Review start, middle and end
   fields with identical scales and plate colors.
3. **First multi-plate world.** Add spaced periodic Voronoi sites and seed
   material independently. Transport parcels with prescribed translations,
   account for gaps and overlaps, and test broad continental collision uplift.
   Compare three seeds with shared scales.
4. **Continental layout and inherited structure.** Compare the original layout
   and collision model against separate assemblies and advected provinces.
   Audit periodic land connectivity, boundary traces and plateau formation.
5. **Extension and breakup.** Compare assembly sizes and inherited structure.
   Resolve continental gaps by thinning until breakup, test both rift controls
   across the cuts and review paired seeds.
6. **General boundaries.** Check normal motion, separate raster repair from
   physical transport, audit breakup provenance and compare ocean–continent
   subduction with a matched control. Audit collision margins and test
   ocean–ocean arcs. Compare fixed motions with bounded changes,
   sustained rifts and connected daughter plates. Audit transport, coverage,
   refinement and common drift over longer histories. **Stop for review.**
   Later, refine overlap and gap resolution and local normal/shear
   classification. Add convergence, transform and rift cases incrementally.
   Test subduction polarity, crust budgets, splitting, preservation of narrow
   fragments and bounded relief before running mixed histories.
7. **Inherited structure and relief.** Carry thickness, deformation age and
   orientation, uplift, resistance and subsidence. Vary relief along belts.
   Test old belts cut by rifts and compare against tectonics alone.
8. **Coupled surface processes.** At intervals during uplift, route runoff,
   retain selected closed basins, incise, smooth and flood by connectivity
   from marine seeds. Check channel persistence, capture and ocean connectivity
   across each join and the corner. Compare with the same seeds without erosion.
9. **Climate.** After uniform runoff works, add periodic temperature and
   moisture transport, elevation and maritime effects. Check continuity,
   rain shadows and sensitivity of drainage to runoff.
10. **Standalone outputs and evaluation.** Export the evolving diagnostic
   layers separately from periodically filtered and resampled conditioning
   fields. Check land masks, straits, ranges, inlets and wrapped windows at
   both resolutions. Compare batches of seeds, 512 vs 768 at fixed extent,
   and aspect ratios at comparable area. Record time and peak memory per
   pass and keep costlier features only where comparisons justify them.

Repeat cut-relocation tests on each new process, translating its forcing
along with its state. Record tolerances for floating operations and rules
for ties. Downstream refinement and game integration are separate projects.
