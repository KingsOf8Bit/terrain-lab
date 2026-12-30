# Project Brief: Dynamic Coarse Terrain Generator for Terrain Diffusion

## Project background and scope

The project is a fully procedural, seed-to-world generator for Minecraft. A dynamic geological simulation first creates the coarse geography of a finite world: continents, ocean basins, shelves, mountain belts, and major drainage systems. Terrain Diffusion then uses the coarse elevation and climate fields as spatial conditioning to add finer relief. The eventual Minecraft mod would build on Terrain Diffusion Plus to generate playable chunks on demand and use its downstream systems for biomes, rivers, lakes, and caves.

The initial world is an undistorted square map with a 1:1 aspect ratio and seamless wrapping on both horizontal axes. A full east–west circuit covers the same distance as a full north–south circuit. The map is a flat torus: opposite edges are identified, but the terrain is not projected onto a curved torus or generated on a sphere. The square is the starting design, not a requirement for wrapping or a claim that it produces better continents. Other aspect ratios may be tested later.

Development begins outside Minecraft. A standalone Python program will generate coarse worlds, and the upstream Python Terrain Diffusion workflow will refine representative regions. Testing those stages together will show which geological processes improve the finished terrain before Minecraft integration begins. Once the Python pipeline works, Terrain Diffusion Plus can be tested with maps exported from Python. The coarse simulator can then be ported to Java if the final mod is intended to run without an external Python dependency.

This brief covers the coarse Python generator: simulation geometry, evolving geological state, surface processes, conditioning outputs, and the tests needed to evaluate them. It does not specify the diffusion implementation, Minecraft chunk generation, or in-game wrapping. Azgaar is an optional downstream tool for societies and lore, not a required step in terrain generation.

## What the finished terrain should look like

The goal is not to recreate specific places or guarantee every landform in every seed. It is to generate enough interacting structures that different worlds regularly contain geographically distinctive regions, without anyone editing an individual map.

| Desired result after diffusion | What the coarse simulation should establish |
| --- | --- |
| Complex coastlines and protected harbors | Coastal valleys that can flood into inlets, projecting headlands, and occasional offshore islands. A sheltered bay needs a connection to open water broad and deep enough to register in the conditioning map. |
| Basin-and-range provinces | Broad zones of extension with staggered, discontinuous uplift blocks and intervening basins. Vary their spacing, orientation, and endpoints. Allow some basins to drain internally. |
| Mountain provinces with distinct histories | Stable continental interiors, inherited fold belts, younger uplift, and rifted margins that can meet or overlap. An Appalachian-inspired province might have aligned ridges beside more rugged uplands; an Arabian-inspired margin might have a highland ending in a steep coastal escarpment. |
| Canyons, Mediterranean-style gorges, and badlands | Connected drainage through uplifted or tilted plateaus, with differences in rock resistance. Supply a major incised corridor or an erodible, dissected region rather than individual canyon walls or gullies. |
| Distinctive continents, peninsulas, island arcs, and semi-enclosed seas | Rifted continental fragments, curved arcs, projecting blocks of continental crust, and basins with ocean gateways. Aim for the interplay of land and sea seen in places like the Mediterranean, Indonesia, or the Indian subcontinent, rather than rounded landmasses with noisy edges. |

The guiding principle is to generate the relationships and let diffusion add local detail. A protected harbor needs both shelter and an open entrance. A basin-and-range province needs several distinct blocks and basins. A canyon needs a river corridor and an outlet. Those relationships should exist before refinement, but the coarse generator does not need to carve every tributary, scarp, or cove. Whether a feature survives refinement is an experimental question, not a guarantee of conditioning.

## Simulation geometry: a flat torus with a square default

Run the simulation directly on a flat grid that is periodic east–west and north–south. There is no physical boundary at either export cut, no map projection, and no stretching. The torus describes which edges meet, not a curved surface on which the terrain is generated or played. A mountain of a given width occupies the same number of blocks everywhere on the map.

Use a 1:1 aspect ratio for the initial world. The target side length is approximately one-thirtieth of Earth's equatorial circumference, using one block per meter for this size reference. A chunk-aligned starting extent is `1,335,840 × 1,335,840` blocks. Use a `512 × 512` coarse grid for initial development and test `768 × 768` if the coarser grid does not preserve enough regional structure for diffusion. Keep horizontal cell spacing equal along both axes.

There is nothing inherently special about 1:1 for the simulation. It provides equal traversal distances and a useful baseline, but it does not make the joins more seamless or inherently produce more interesting continents. Keep width and height independently configurable so ratios such as 3:2 can be tested later using the same simulation and wrapping rules. Generate each aspect ratio directly rather than stretching an existing raster. When comparing ratios for terrain quality, use batches of seeds and keep total area, cell spacing, and landform settings comparable so that extra area is not mistaken for an aspect-ratio effect.

The 1:30 Earth comparison sets the approximate world size, not the size of every landform. Set continent spacing, massif footprint, and vertical relief independently so a shorter range can contain fewer substantial massifs rather than the same number of shrunken peaks.

Store fields as `(Nz, Nx)` arrays. Resolve wrapped coordinates with `x % Nx` and `z % Nz`, using the corresponding period on each axis even when the periods are equal. Use the shortest wrapped displacement along each axis for local distance calculations. Diagonal neighbors can cross both joins at once. Export one complete period without duplicating the first row or column: opposite-edge samples are neighbors, not copies, and their values need not be identical.

Apply the same geometry throughout the simulation:

- Plate assignment and motion use wrapped distances and transport crust across both joins without changing its identity, age, or deformation history.
- Deformation and erosion compute boundary normals, slopes, smoothing, and other neighborhood operations across both joins. A belt crossing a corner is still one belt.
- Drainage and ocean connectivity use ordinary wrapped neighbors. The raster perimeter is neither an outlet nor a dam. Identify oceans from designated marine basin cells and connectivity, not from contact with an array edge.
- Climate and resampling use periodic transport, interpolation, and filtering. Neither cut introduces a temperature jump, wind boundary, or special padding rule.

Do not apply polar buffers, edge-based crust loss, or border-based ocean and river rules. The perimeter exists only in storage and display.

## Dynamic coarse simulation

### 1. Initialize plates and crust

Accept a seed and configuration defining the simulation grid, block extents, sea level, simulation duration, and landform scales. Use reproducible random streams for initialization, plate-motion changes, and later events. A change to erosion or volcanism settings should not inadvertently move the starting continents.

Initialize irregular plate regions using a Voronoi partition with periodic distance on both axes. An equivalent implementation can evaluate the plate seeds in a 3 × 3 tiling, including diagonal copies, and keep only the central rectangle. Constrain seed spacing enough to avoid unwanted clusters while allowing a range of plate sizes and shapes.

Initialize continental and oceanic crust separately from plate ownership. A plate can carry a continental core, a shelf, and surrounding ocean floor. The initial partition establishes which material moves together; it does not prescribe the final continental outlines.

Maintain a compact, evolving state:

- Per plate: identifier, velocity, and any parameters used to update motion or govern breakup.
- Per crust sample: plate identifier, crust type, age, thickness or a buoyancy proxy, and time since significant deformation.
- Per sample or terrain region: uplift or subsidence history, inherited structural orientation, erodibility, and any persistent drainage information needed by later steps.

### 2. Move crust and resolve plate interactions over time

Advance the world in bounded time steps. Start with prescribed plate velocities in the rectangular coordinate system, with seeded changes between geologic intervals where useful. Let crust move with its plate and carry its properties. Recomputing plate ownership from moving seed points alone is not enough: it can redraw boundaries without transporting the crust, its age, or its inherited structures.

A practical first implementation is to move crust samples on the coarse grid, resolve overlaps and gaps locally, and rebuild the fields used for boundary detection. A particle-based representation with a spatial index is an alternative if raster transport causes excessive mixing or loses narrow fragments. Make collisions, crust creation, and crust removal explicit before optimizing the update strategy.

At each step, decompose relative plate motion into movement across and along the local boundary. Use the cross-boundary component to distinguish convergence from divergence and the along-boundary component to identify shear. Let the outcome depend on crust type and history.

| Interaction | Coarse update |
| --- | --- |
| Ocean–continent convergence | Consume oceanic crust on the subducting side. Form an offshore trench and an uplift or volcanic belt on the overriding side. |
| Ocean–ocean convergence | Choose subduction polarity using a buoyancy or age heuristic. Form a trench and a curved volcanic arc, varying relief along the arc rather than building an uninterrupted wall. |
| Continent–continent convergence | Thicken crust and build a broad highland or mountain belt. Preserve deformation orientation so erosion or later tectonics can expose an inherited directional pattern. |
| Continental extension | Thin crust and lower rift basins while leaving or raising adjacent blocks. Where extension is broad, distribute it across offset fault blocks rather than concentrating all relief along one line. Sustained rifting can split off a fragment and open a new basin. |
| Seafloor spreading | Create young oceanic crust at an opening ridge, move it away with the plates, and allow it to deepen as it ages. |
| Transform or oblique motion | Offset existing structures and concentrate deformation where boundary geometry and motion favor it, without turning every shear zone into a continuous mountain belt. |

The first model does not need to solve mantle flow or plate-driving forces. If prescribed motion produces repetitive or disconnected histories across seeds, test whether simplified boundary-derived influences such as slab pull and ridge push improve the results.

### 3. Preserve inherited structure and build regional relief

The reason to simulate through time is that present-day topography should not depend only on present-day plate boundaries. Track where crust was thickened, stretched, or reoriented, and let those changes affect later steps:

- Long-stable continental cores can become more resistant to later deformation. Treat this as a craton-like strength heuristic, not as a rule that old terrain must always be flat.
- A younger rift can cut an old collision belt, leaving related structures on opposite sides of a new sea.
- Renewed uplift can raise a partly eroded range while retaining older structural orientations. Differences in erodibility can then distinguish aligned ridges from neighboring rugged uplands.
- Uplift and subsidence should vary along a belt. A short belt can have a few major massifs separated by passes instead of a uniform crest.
- Optional magmatic processes can add broad volcanic uplands or flood-basalt plateaus. A plate moving over a long-lived hotspot can leave a track of islands or seamounts. Test these extensions after the core tectonic and erosion loop works.

Derive elevation and bathymetry from the evolving crustal state, including buoyancy, accumulated deformation, and age-dependent ocean depth. Use regional rules to produce broad shelves, escarpments, and basins where the history supports them. Let those rules interact rather than placing landforms as unrelated overlays on the final map.

### 4. Couple uplift to drainage, erosion, and coastal flooding

Run surface processes at intervals throughout the geologic history rather than carving everything into the final tectonic surface. The initial model only needs enough coupling for landforms to retain evidence of how they formed.

1. Route simple runoff on the current terrain and accumulate upstream flow. Preserve some closed basins rather than forcing every depression to drain to the sea.
2. Incise channels according to flow, slope, and rock resistance. A simplified stream-power rule can drive this pass without simulating water and sediment parcel by parcel.
3. Carry selected major drainage corridors through subsequent uplift. Retain them where incision can keep pace; allow rerouting or capture elsewhere. This gives some rivers a way to cross rising plateaus instead of always draining around them.
4. Apply slope smoothing and, if useful, a simple slope-failure rule. Uplift, rock resistance, runoff, and time since deformation should shape the contrast between active and older terrain.
5. Update ocean connectivity as the surface and relative sea level change. Flood low terrain connected to the sea to form drowned valleys, inlets, and island groups. Keep below-sea-level enclosed basins distinct from the ocean. Flooding and drainage both use the same periodic neighbors as the tectonic simulation.

Start with uniform or otherwise simple runoff so the terrain passes can be tested independently. Add custom climate once the geography works. Use a periodic temperature baseline, then account for elevation, maritime moderation, and wind-driven moisture. A warm middle with colder approaches to the north–south cut is possible, but those approaches meet in one continuous cold belt rather than at two separate poles. If seasonal forcing differs across the warm belt, blend it smoothly through the cold belt. Temperature, wind, and moisture transport must not jump at either export cut.

## Outputs and the diffusion handoff

The first deliverable is:

`seed + configuration → coarse elevation, bathymetry, and diagnostics`

Keep the master elevation as a floating-point field with a defined sea-level datum. Record grid dimensions, units, axis conventions, cell spacing, the mapping to Minecraft blocks, and the two wrapping periods. Record both periods even when they are equal. Export diagnostic layers for plate ownership, crust type and age, uplift history, drainage, and land–ocean connectivity. Those layers explain how a seed produced its geography; they are not all Terrain Diffusion inputs.

Prepare a separate conditioning raster by filtering and resampling the master elevation onto the model's grid. Use periodic samples across both joins, including at the corners. Preserve the broad expression of the geography: the valley corridor, basin chain, submarine shelf, or open entrance to a harbor. Keep fine features out of the input if the conditioning grid cannot represent them cleanly.

Inspect the resampled land mask as well as the master map. If a strait is already closed after resampling, stronger conditioning cannot communicate the missing opening. Change the generator or the scale mapping if that class of feature consistently disappears. Add custom climate rasters after elevation-only experiments establish a useful baseline.

## Validation and first milestone

Validate both the dynamic simulation and what its output gives diffusion:

- Check the evolving state. Use synthetic convergence, rifting, and spreading cases to verify that crust retains its properties as it moves, that creation and removal occur where expected, and that relief does not grow unchecked. Inspect several time slices rather than judging only the final image.
- Check both joins and the corners. Test crust crossing east–west, crust crossing north–south, and diagonal transport across a corner. Include at least one drainage or ocean-connectivity case that spans a join. Cyclically shift each test state and its coordinate-dependent forcing away from the cuts, rerun it, undo the shift, and compare. Differences should be limited to documented numerical tolerances or tie-breaking. Look specifically for dropped crust, accidental edge padding, and false drainage outlets.
- Run the seam and corner tests on both a square and a non-square grid. The square default should not hide code that accidentally uses one axis's length to wrap the other.
- Measure what each pass contributes. Compare dynamic tectonics alone, dynamic tectonics with inherited regional structure, and the full version with coupled drainage, erosion, and flooding. Use the same world seeds and hold the diffusion settings fixed within each comparison.
- Refine representative regions outside Minecraft. Include a sheltered inlet, a basin-and-range province, an uplifted drainage system, and regions crossing the joins. Extract preview windows with wrapped context across either axis or both, rather than handing the model two unrelated edges. Compare the master map, the resampled input, and the refined result to identify where a feature was lost.
- Benchmark separately. Measure coarse simulation time and memory on a gaming PC independently of diffusion. Refine sample regions rather than baking the full world. Add more expensive processes only when they fix a recurring deficiency across seeds.

The success criterion is a generator that repeatedly produces distinct, coherent worlds without hand edits. The coarse simulation is doing enough when diffusion can add convincing local relief without having to invent the geographic relationships that make each region recognizable. If a relationship fails repeatedly, change the generator or the conditioning rather than fixing individual worlds.

## Later integration

A periodic coarse map does not automatically make Terrain Diffusion or Minecraft seamless. The diffusion integration must handle sampling noise and tile neighborhoods consistently across both axes. The Minecraft integration must separately handle cross-edge chunk loading, visibility, and player traversal. A successful traversal wrap does not, by itself, make fluids, redstone, or pathfinding behave as though opposite-edge chunks were ordinary neighbors; those are separate integration questions.

The intended end state is a complete coarse world generated once per seed, stored as a flat dataset that is square by default, then refined and converted to playable chunks on demand. The Python generator's job is to ensure that neither export cut was ever a physical boundary in the first place.
