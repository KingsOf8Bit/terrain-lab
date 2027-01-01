# M21 decision • inherited continental relief

**Keep `--basement platform` opt-in for map review.** It produces rolling
uplands and a basin within an existing crescent of ranges. Success depends
on how much undeformed continental basement survives. It also redirects
rivers, joins two fragments and reduces shallow shelves. Keep M20 available
unchanged. The two negative-endmember trials are useful for replay only.

## What made the controls stark

In 355 and 9319 the median 29 km range of inland beds at 800–1800 m
started at 209 and 182 m. Most were near the bottom of that height band.
By step 192 the corresponding ranges were 1981 and 1760 m. About 81% and
82% of those middle beds were on fronts with at least 1 km of local relief.
Quiet interiors had median heights of 549 and 610 m, beside high terrain
with almost 3 km of retained uplift. The clean palette hides some rolling
relief within the green interiors. The abrupt mountain fronts also show
up in the bed profiles and thickness fields. At 355's steep middle beds
the median cut was 92 m versus 740 m of retained uplift.

## Results

Each pair is M20 → platform at step 192. A broad patch has ≥64 connected
inland cells between 800 and 1800 m with ≤600 m range over 29 km.

| Seed | Median middle range (m) | Area in broad patches (cells) | Largest patch | Grooves | High lake cells | Seconds |
|---|---:|---:|---:|---:|---:|---:|
|355|1981 → 1257|169 → 275|169 → 110|721 → 712|665 → 656|97 → 105|
|9319|1760 → 827|302 → 2878|162 → 1815|450 → 467|515 → 537|104 → 111|
|2026|1284 → 668|2051 → 6029|1313 → 3435|450 → 478|642 → 599|103 → 99|

The local thickness response amplified short variations. A smoother regional
root with a negative low end still left **zero** broad patches on 355.
A positive platform beneath differentiated shields worked across both
review seeds and advanced to 2026. The uplift is inherited at initialization.
Stretch and shortening weaken its expression. Subsequent incision and
deposition remain on the moving crust.

- **9319** shows the clearest change. On the same 1815-cell footprint,
  median relief at 13, 29 and 65 km rose from 73/191/769 to 146/366/1141 m.
  A closed basin holds a lake up to 35 m deep. The largest river's mouth
  moved only three cells, but the new mouth shares just 2591 of 4556
  original runoff units. This is a significant catchment change.
- **355** gained three smaller patches along the belt. A pronounced
  front remains. In the step-96 extended basin near (181,339), 0.19 log
  stretch coexists with 2351 m of retained uplift. Platform support adds
  only 34 m there. In 9319 another lake bed at step 96 later carries
  2412 m of uplift on the same parcel. Durable rift valleys remain unproven.
- **2026** gained the broadest rolling upland across the cuts. Its mean
  height rose from 696 to 1259 m and its median 29 km range from 217 to
  339 m. The second major outlet shifted 36 cells eastward while retaining
  1547 of 1854 runoff units. Only 55% of major primary-route assignments
  stayed within five cells of their original mouths.

Across all 16 alignments of 4×4 averaging, one connected reduced patch
overlapped at least 109/110, 1781/1815 and 3365/3435 native cells of the
largest platform patches in table order. Averaging smooths transitions.
Absolute counts of steep middle beds actually increased in all three
native worlds. This treatment leaves scope for more varied smaller ranges.

## Coastal and material checks

All tracked final marine anchors remained connected at native and reduced
scales. The narrow 2026 gate stayed three cells wide with best depth
1576 → 1569 m. Two of 355's continental islands joined. The 2026 volcanic
trio still retained multiple bodies in all alignments. The three 4–15
cell volcanic islands still had zero separate reduced hits. Removing
surviving volcanic stock alone took all 95 shallow marine samples in the
wrapped (479,314) crop below −500 m in both runs. Broad gentle shelf
centres fell 8 → 2 even with M20 settling off. The prior settling result
was 8 → 0. Carry bank edges, shelf durability and fixed-extent resolution
into the coastal follow-up after review.

Dry area rose 0.39–0.51 percentage points. Tectonic histories, crust ledgers
and gross volcanic input matched. Sediment export grew about 8–14%.
Sediment and volcanic errors stayed below 0.00001 cell-metres. No defaults,
sea levels or continent masks were tuned.

## Reproduce

Run from `coarse-generator/` with fresh output paths.

```bash
uv run --locked pytest -q --tb=short
bash tests/inland_smoke.sh ../runs/m21-check
bash tests/inland_replay.sh ../runs/m21-replay
```

See [measurement notes](tests/inland_methods.md) and the saved
[review packet](../runs/m21/README.md) for evidence and individual runs.
