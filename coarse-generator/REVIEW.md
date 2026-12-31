# Gate 4 map review

All maps use 512 × 512 cells, eight plates, sea level 0 m and limits
−6000 to +6000 m. See [commands](README.md#gate-4--continental-layout-and-inherited-structure)
and [all measurements](../runs/m4/comparison.csv). Click a seed for the
original and revised maps. Shares are percentages of total land. Sizes
are counts of cells in the next four largest eight-connected components.

| Seed | Model | Step | Land % | Largest share % | Sizes 2–5 | Winding |
|---|---|---:|---:|---:|---|---|
| [42](../runs/m4/comparison-42.png) | Original | 0 | 32.34 | 88.88 | 6152, 1677, 714, 629 | None |
| 42 | Original | 24 | 30.97 | 76.88 | 6247, 6017, 2693, 1677 | Largest, z |
| 42 | Revised | 0 | 33.61 | 24.16 | 20602, 15683, 12285, 6271 | None |
| 42 | Revised | 24 | 31.15 | 21.32 | 15191, 13727, 6987, 5666 | None |
| [137](../runs/m4/comparison-137.png) | Original | 0 | 33.85 | 88.36 | 4708, 2822, 433, 284 | None |
| 137 | Original | 24 | 33.40 | 53.81 | 12780, 10074, 5034, 4783 | None |
| 137 | Revised | 0 | 35.99 | 29.15 | 25761, 14555, 9381, 7679 | None |
| 137 | Revised | 24 | 33.61 | 32.62 | 24164, 11708, 6028, 3616 | None |
| [2026](../runs/m4/comparison-2026.png) | Original | 0 | 30.06 | 85.71 | 7314, 1000, 977, 668 | None |
| 2026 | Original | 24 | 28.62 | 78.69 | 8381, 3695, 1569, 1007 | None |
| 2026 | Revised | 0 | 35.73 | 27.01 | 19500, 18745, 11544, 9220 | None |
| 2026 | Revised | 24 | 31.70 | 38.42 | 11803, 9561, 8516, 7654 | None |

## What the arrays show

**Layout.** The original initializer thresholded one periodic field with a
1,100,000-block spectral scale at 0.15. Its connected high regions could
span much of a 1,335,840-block period. All three worlds already had a
dominant component before motion. Total initial land increased by about
1.3–5.7 percentage points with the revised layout. These three seeds share
a sea level and differ in land area.

**Collision.** Retired continental thickness goes to surviving continental
cells. Originally a normalized triangular kernel reached 22 cells per axis
and weighted recipients by squared remaining capacity. The same rule
across each belt smoothed differences as parcels approached 65 km.
Accumulated uplift tracks 0.14 m per meter added. The master elevation
uses thickness directly, then a five-cell triangular filter across both
axes. The 65 km limit maps to 4620 m. Large capped patches stay flat even
after the filter. All measured heights were inside the color limits.

| Seed | Original capped cells | Original filtered cells at 4620 m | Low-relief high cells, original → response only → revised |
|---|---:|---:|---:|
| 42 | 0 | 0 | 56 → 13 → 184 |
| 137 | 757 | 432 | 364 → 10 → 104 |
| 2026 | 3175 | 1752 | 2881 → 125 → 63 |

Low relief here means a range below 10 m across a cell and its four
axial neighbors at a center height of at least 3000 m. Neither revised
response run group had any 65 km cells or 4620 m plateaus. Seed 42
illustrates how a broad smooth belt can still look flat. The revised
layout has 9978 high cells there versus 6186 originally. The response-only
comparison holds geography fixed. The tradeoff is material rejected by
the shortening limit. In the revised runs, 3.28%, 1.50% and 20.42% of
merged continental thickness respectively left the budget after the
redistribution attempts. Seed 2026 is particularly sensitive to this limit.

**Boundary streaks.** The discrete solver creates fresh ocean floor at
every vacant destination on its previous owner's plate, even for narrow
oblique openings. It does not resolve shear separately. In the original
final plate maps, 317, 334 and 321 cells respectively had a different owner
on both sides along at least one axis. Of these, 54, 91 and 30 were born
in gaps. The rest were transported original material. These counts include
tips and diagonal stair steps. A separate test on the binary gap-fill mask
found 128, 156 and 138 narrow cells, of which 77, 92 and 74 touched a
plate boundary. Every surviving gap parcel traced back to a logged gap
site and matched its expected age and wrapped displacement. Fine streaks
remain a limitation of the raster ownership and gap rules. No postprocessing
was applied to hide them.
