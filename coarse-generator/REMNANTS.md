# M19 · Volcanic construction and old belts

Keep active-only arcs as the default. Try **`--arc-build-time 6`** with
`--surface` for wider map review. [Render one world](../docs/rendering-maps.md)
or open the local [decision memo](../runs/m19/decision.md).

## Source, transport and removal

The original [oceanic arc model](ARCS.md) supplies a local amplitude
`A` in metres, including its existing along-strike modulation and upper
plate mask. Ocean–continent belt support and trenches remain transient.
In the experiment each arriving column receives external igneous rock

```
added = max(A − gross, 0) × (1 − exp(−dt / build_time))
gross = gross + added
```

The build time is in model steps. Continuous activity with constant
amplitude builds 63% in one such interval and 95% in three. The target
bounds **total** construction on a parcel even after an erosion cycle.
It supplies no negative flux when activity weakens. The source is a
parameterized mantle input driven by ocean–ocean subduction. The entire
slab still leaves the tectonic ledger. As with sediment, one metre of stock
corresponds to one metre of surface height. Loading, density contrasts,
magma plumbing and submarine abrasion are unresolved.

The surface history uses the actual survivor indices verified against
`crust_id`. It transfers gross construction, accumulated volcanic removal
and last activity, then builds once before routing. New, repaired and
split IDs start empty. The old ID's remaining material leaves with that
ID, including numerical removals. Collision, subduction, unsupported and
numerical losses partition retirement. Ownership changes alone leave the
stock intact. Seafloor aging still lowers the substrate.

The active target is excluded from `World.elevation` when assembling the
experimental surface. The tectonic state still supplies the original
instantaneous forcing. With the review flags the checkpoint identities are

```
tectonic_m = reference_m + massif_m + volcanic_gross_m
volcanic_m = volcanic_gross_m − volcanic_cut_m
elevation_m = tectonic_m − cut_m + sediment_m
```

The NPZ stores the source as `arc_target_m` in place of the control's
`arc_m`. It also stores `volcanic_added_m` for the last tectonic interval
and `last_arc_step` for any positive source on the carrier, zero if never
active. Each surface substep removes sediment cover, then volcanic rock,
then substrate. This approximates sediment as the uppermost cover even
after renewed eruption. `cut_m` includes volcanic removal. All eroded
rock enters the ordinary sediment transport once. Subsequent mixing loses
lithology. `volcanism.csv` checks previous + built − retired − eroded =
remaining each step, in metres summed over equal-area cells. Multiply by
pitch squared for cubic metres. `surface.csv` follows all mobilized material
through recycling, deposition and export. `budget.csv` remains the independent
tectonic rock ledger.

## Reproduction

Run from `coarse-generator/` in a fresh destination under `../runs`.

```bash
export UV_CACHE_DIR=/tmp/terrain-uv MPLCONFIGDIR=/tmp/terrain-mpl OPENBLAS_NUM_THREADS=1
bash tests/remnant_replay.sh ../runs/m19-replay
```

The [initial comparison](tests/remnant_plan.md) and
[midpoint trial](tests/remnant_followup.md) use 1103 and 2026. All runs
keep M18 blocks and weighted plates, M13 traction and the exact M17 mild
surface. Each has 192 steps on 512² with pitch 2609.0625 m, one surface
interval per step, no passive margins, and fixed reference datums
207.337319 and 337.736274 m respectively. The original initializer and
traction remain available. Per-arm commands, configs, numerical arrays,
timings and tests live in the [run archive](../runs/m19/replay.md).

## Evidence

- In the [shutdown case](../runs/m19/arc-profiles.png), the six-step crest
  went from +546 m at the last active step to +528 m one step later.
  After 72 quiet steps the same ID carried 4,401 m of volcanic rock at
  −115 m. An otherwise identical deeper platform stayed submerged in the
  matched four-step trial.
- [Docking](../runs/m19/belt.png) kept the same 25 host IDs as the strait
  closed. Mean distance to marine water increased from 18 to 54 cells.
  Mean retained uplift changed only 1.3 m in the 102 steps after convergence
  stopped. Mean cumulative cut increased 60 m. Existing thickness and
  erosion suffice to trace this old belt. A directional resistance field
  tied to shortening and exposure would need a separate test for parallel
  ridge and valley structure.
- Six-step construction left small, isolated remnant islands on both
  maps. All five disappeared as dry land at the tested 4×4 averaging
  phase. Submerged ridges persisted. Four steps produced longer narrow
  chains, while eight lost all isolated old islands on 1103. No monitored
  marine pocket lost access. Narrow grooves increased, mainly over oceanic
  crust. [1103 regions](../runs/m19/analysis/1103-regions.png) ·
  [2026 regions](../runs/m19/analysis/2026-regions.png)
