# Continental extension review

[Run commands and model](README.md#gate-5--continental-extension-and-breakup) ·
[All ranked component sizes](../runs/m5/components.csv) ·
[Controlled sections](../runs/m5/rift-sections.png) ·
[Inheritance section](../runs/m5/section.png)

## Initial layout

The original gate 4 assemblies are preserved under `runs/m5/baseline/`.
All measurements use elevation above 0 m and eight connected neighbors,
including both periodic joins and corners. Counts are cells. The CSV
contains every rank and both winding flags. The six starting maps all
have eight plates and 512 × 512 samples. None of their land components
winds around a full period.

| Seed | Assembly size rule | Land | Five largest connected components |
|---|---|---:|---|
| [42](../runs/m5/comparison-42.png) | Original | 33.61% | 21,285 · 20,602 · 15,683 · 12,285 · 6,271 |
| 42 | Wider | 34.17% | 34,555 · 22,097 · 10,639 · 6,211 · 3,078 |
| [137](../runs/m5/comparison-137.png) | Original | 35.99% | 27,507 · 25,761 · 14,555 · 9,381 · 7,679 |
| 137 | Wider | 37.69% | 39,961 · 27,623 · 10,232 · 7,763 · 4,178 |
| [2026](../runs/m5/comparison-2026.png) | Original | 35.73% | 25,294 · 19,500 · 18,745 · 11,544 · 9,220 |
| 2026 | Wider | 36.09% | 39,514 · 20,774 · 11,323 · 5,967 · 5,864 |

Only the main assembly radius progression changed. For normalized rank
t from 0 to 1 the multiplier changed from 0.43 − 0.19t to
0.18 + 0.35(1 − t)^1.65. The existing placement rule uses radius for
clearance, so center positions can also change. The same warp, lobe and
fragment rules remain. The larger first assembly coexists with smaller
continents, offshore fragments and open ocean in these three samples.

## Why the seed 42 crest is broad

The [transect](../runs/m5/section.png) and [values](../runs/m5/section.csv)
use the pre-extension assembly layout at x = 139, z = 205–320 on step 24.
The replay verifies identical initial elevation, prescribed velocities
and parcel IDs at all saved times. Only the seeded compliance weights are
disabled in the control. The model exposes no additive inherited-belt
height. The starting relief curve follows original continental thickness
by surviving parcel ID. The small interruption at z = 258–259 is oceanic
gap fill in this baseline.

Across z = 230–254 the average starting relief is 1,250 m and accumulated
uplift is 3,151 m. The unfiltered mean is 4,401 m and the five-cell
filtered mean is 4,377 m. The final step adds less than 0.000001 m on the
crest. The thickening limit of 55% of the starting thickness has already
been reached to numerical precision. Broad redistribution and similar
starting thicknesses produce the shape, with filtering rounding the edges.
The inherited compliance switch changes crest height by less than 1e-8 m
but shifts the filtered elevation by about 33 m at z = 302 on the flank.
This conclusion is specific to this patch.

## Rift controls and world runs

Both controls start with the same continental strip. At z = 0, the
[limited case](../runs/m5/limited/evolution.png) lowers the center from
980 m to about −1,116 m and thins the crust from 39 km to 24.1 km.
Motion stops after step 2. No oceanic crust is created, even though the
basin lies below sea level. In the [sustained case](../runs/m5/sustained/evolution.png)
the opening reaches log stretch 0.754 and center thickness 18.9 km at
step 3. The next step creates 256 oceanic samples, followed by spreading
to a six-cell-wide strip of 768 samples at step 6.

In each comparison the top row isolates the initializer. Both bottom
maps start from the new layout and use the same motion. Only extension
handling changes. All elevation maps use −6000 to +6000 m.

| Seed | Final land | Continental splits | Breakup births | Surviving new ocean, instant → extension |
|---|---:|---:|---:|---:|
| 42 | 28.80% | 5,095 | 883 | 38,518 → 35,033 |
| 137 | 33.01% | 4,772 | 971 | 43,246 → 39,055 |
| 2026 | 32.56% | 4,204 | 792 | 40,156 → 36,841 |

Fewer oceanic births do not guarantee more emergent land. Thinning also
lowers the adjacent continental flanks. This experiment uses local raster
vacancies as the opening signal. Oblique motion can still create narrow
features. The donor stencil can draw from multiple nearby continental
patches, and thinned material carried away from the opening may stay
continental even below the breakup thickness. Elapsed steps and rupture
thresholds have no geological calibration.
