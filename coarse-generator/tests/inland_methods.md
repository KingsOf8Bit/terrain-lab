# M21 measurement notes

## Three inherited histories

All arms use the M20 centres settings with one surface update per tectonic
step. Crust, plate IDs, velocities, extension, thickening, sea reference,
M17 erosion parameters and volcanic forcing stay fixed. Only the elevation
response of the old exposed continental basement varies. There is no added
rock. Positive and negative offsets approximate compositional buoyancy.

At initialization, independent wrapped Gaussian fields with standard
deviations of 32 and 9 km describe broad domains and smaller variations.
They use a separate [seed, 21] stream. Inherited belts favour weaker roots.
These scales and amplitudes are hypotheses for testing, not calibrated densities.

- **Local** (`basement` directory, bare `--basement` or `--basement local`)
  uses a saturating contrast from −320 to +950 m with a sharp dependence
  on the column's surviving unshortened thickness from 35 to 39 km.
- **Regional** (`--basement regional`) averages initial root maturity
  across a 16 km Gaussian neighbourhood and halves the secondary weight
  from 0.32 to 0.16. The low end remains −320 m. Log stretch E reduces
  expression by exp(−4E). The stored property itself stays with the crust.
- **Platform** (`--basement platform`) uses the regional response with
  a modest positive platform endmember of 220 m beneath a possible 950 m
  shield. Taper on columns initially 33–37 km thick limits its extension
  into thin margins. Endmember and taper were tested together. The
  relative contribution of each remains open.

All three attenuate support by exp(−U/2000 m) for retained uplift U.
The same periodic triangular stencil as the ordinary crust response
spreads the resulting support. The fresh material field is `basement_m`
and the realized term is `basement_support_m`. Survivors carry composition
by parcel, repairs inherit it locally, and new stretched samples average
the donor pool. New ocean gets zero. When a parcel is lost, its exposed
composition disappears. The upper crust governs the property after
collision. No attempt is made to exhume it from the buried ledger.

The normal elevation rebuild includes support before M17 massifs and
M19 construction. The massif toe may therefore respond differently.
Cumulative incision and sediment are still applied after rebuilding.
The audit compares bare references, massif support, gross volcanic
construction and the final bed independently. Subtracting surviving
volcanic stock in the coastal diagnostic holds cut and sediment fixed.

## Screens

- Heights are relative to each control's fixed sea reference. Inland
  means a fully positive 21×21 window. This bed screen can include lakes.
  Report lake depths separately. Use peak-to-trough ranges in periodic
  5, 11 and 25 cell windows (13, 29 and 65 km).
- Middle beds are 800 to below 1800 m. Gentle means ≤600 m of 11-cell
  relief and steep means ≥1000 m. A broad patch has ≥64 face-connected
  gentle middle cells. These thresholds are diagnostics only.
- At t192 average signed heights over 4×4 cells at all 16 periodic
  offsets. Repeat with 5 and 3 reduced cells for inland and range.
  Both the footprint and the support of the window change. Reduced
  counts are native area equivalents. The strongest survival check uses
  the largest single overlap with the same final platform patch.
- Select a surviving original ID in a dense part of that largest patch.
  Follow it through t0, 24, 96 and 192. This illustrates mechanisms and
  has selection bias. Use whole-world measurements for prevalence.
- Coastal groups, marine gates, grooves, high lakes and fractional river
  sources reuse the M20 definitions in tests/coasts_methods.md. Mouth
  comparisons use the top ten targets and shared source weights. For
  each original pocket check the connected ocean, independent widest
  path and deepest sill. Island counts use stock-supported oceanic
  bodies separately from fragments with continental crust. The 355
  three-peak screen tests connectivity of the exact summit blocks.
- Times include concurrent runs, output and diagnostics. Compare them
  as end-to-end observations. The interrupted regional run stopped with
  process status 143 after t24. Full reruns replaced it for evaluation.
