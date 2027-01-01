# M20 map review

**Keep the defaults.** Review setback and volcanic centres together as an
opt-in alternative to M19. They exchange some linear chains for shorter,
broader islands at similar input. Do not include shelf settling in that
preset. It fills some of the platforms it was intended to sustain.

## Results at step 192

Each pair compares M19 six-step construction with the selected treatment.
Lengths and areas use native cells. Input is millions of cell-metres.
The last row is the predeclared holdout, opened after selecting the treatment.

| Seed | Input | Long trench cells | Longest axial run | Volcanic dry area | Islands ≥16 cells | Shallow volcanic highs | Seconds |
|---|---:|---:|---:|---:|---:|---:|---:|
|1103|41.53 → 40.63|302 → 149|62 → 26|444 → 703|8 → 12|572 → 562|95 → 100|
|2026|48.48 → 47.38|182 → 148|21 → 35|214 → 485|4 → 8|364 → 589|105 → 108|
|7351|51.88 → 44.69|296 → 123|28 → 14|68 → 159|1 → 3|171 → 305|119 → 121|

**Geometry.** At 1103 (z115, x325), subtracting the trench alone raises
the bed from −6013 to −4413 m and removes the dark line. The age contrast
and arc remain. On the sinusoidal seam fixture the RMS second difference
of the trench centre falls from 0.546 cells to 0.180 with fitting alone
and 0.254 with setback. A perfectly straight contact remains straight with
fitting alone. Setback bends both fronts and preserves 13 cells of separation
on that control. The first displacement increased 2026's long-run count
from 182 to 208. Setback reduces the total but leaves a 35-cell straight
segment at x255, away from the plate edge. Straight features persist.

**Island geography.** Geometry alone reduced volcanic dry area to 427 and
152 cells in the review seeds. The first centre threshold cut construction
by 14% and 18%. The revised threshold places more rock near summits and
leaves genuine gaps. Maximum oceanic island spans changed from 33 to 29,
13 to 21 and 9 to 12 cells in table order. No continuous wall appeared
in the sampled final regions. The 12 and 13 medium continental fragments
in the review worlds still dominate the larger groups.

- In 2026 the six small volcanic islands around x270 lose their group
  identity even in the reduced control. A different group around (95,349)
  with 60, 25 and 41 cells and mean nearest-shore spacing 7.6 cells retains
  two or more bodies in 16/16 alignments and three in eight. Two larger oceanic
  remnant islands near the north/south cut now survive all alignments.
- In 1103 the 5, 127 and 12 cell group retains two bodies only twice.
  Setback alone had a different group near (230,326) retaining two in all
  alignments. Concentrating supply can erase a promising chain.
- In 7351 all three small volcanic neighbours of the 407-cell fragment
  vanish in every alignment. The largest volcanic island survives 11/16.
  This is a native-scale gain with weak evidence for robust groups.

**Shelves.** Broad platform centres decline from 127 to 39 and 177 to 8
under M19. Only 6 and 3 of the original centres still qualify. Of 102 and
133 surviving original parcels, 75 and 126 emerged. The shelf-only trial
intercepts 5.52 and 5.21 million cell-metres of offshore sediment. The
shallow band grows in both seeds, but platform centres end at 53 and zero,
with maximum band widths 9 and 5 cells versus 9.2 and 7. Parcel 99047 in
1103 stays wet and its local relief drops from 101 to 90 m versus control.
Parcel 243686 in 2026 crosses the x cut, accumulates 118 m of sediment
versus 2.5 m, and emerges at +7 m instead of remaining at −109 m. The
extra settling stops at 60 m depth within each pass. Subsequent ordinary
deposition and transport can still fill that space.

**Passages.** The selected treatment keeps all tracked native pocket
anchors marine at steps 24, 96 and 192 and all final anchors connected in
every alignment. The early 2026 passage remains 50 cells wide. The large
1103 entrance narrows from 62 to 47 cells. Its best depth stays 3039 m.
In 2026 pocket 3 the centre remains about 5 km deep behind a three-cell
entrance with best depth 1607 → 1576 m. Combining settling with centres
leaves that native route open but cuts it in shifts (0,3) and (1,1).
The designated marine site is inside the pocket. It becomes isolated
from the largest sea, explaining the simultaneous disappearance of
three other marine anchors in the connectivity diagnostic.

**Other changes.** Plate history, events and crust ledgers match throughout.
Moving the overriding continental belt with the trench also changes relief
on land. The main 1103 river moves from (406,425) to (390,435), sharing
2549 of 2629 runoff units. The largest 2026 outlet moves one cell on each
axis. With settling alone it moves about 20 cells. Selected-treatment
groove counts change 679 → 616, 437 → 450 and 399 → 443. Inland high
lake cells change 360 → 389, 606 → 646 and 593 → 578. Dry coverage rises
by at most 0.11 percentage points. Cumulative volcanic and sediment
errors are below 0.00001 cell-metres. Timing includes concurrent runs.

Stop for map review. The key uncertainties are the remaining straight
segments, outlet sensitivity and whether small neighbours survive averaging.

## Reproduction and evidence

From `coarse-generator/` use a fresh destination.

```bash
uv run --locked pytest -q --tb=short
bash tests/coasts_smoke.sh ../runs/m20-check
bash tests/coasts_replay.sh ../runs/m20-replay
```

The saved run is `../runs/m20/`. Start with `analysis/1103/trench.png`,
`analysis/2026/passage.png` and each seed's `survival.png`. Review
`regions.png` and `shelf.png` for the matched crops and profiles.
Each arm has a command log alongside its seed directory, with config,
history, ledgers, numerical checkpoints and clean final PNG inside.
`analysis/<seed>/<arm>/` contains clean maps at 0, 24, 96 and 192, budgets,
island membership, routes, gates and all phases. See `methods.md` in
the run or [the measurement notes](tests/coasts_methods.md).
