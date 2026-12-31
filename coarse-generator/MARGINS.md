# Experimental passive margins

M13 traction remains the default. Run these commands from `coarse-generator/`.
Use a fresh output directory for each simulation.

```bash
uv sync --locked
uv run --no-sync python -m coarse_world.review --seed 137 --traction --margins --passive-only --out ../runs/passive-137
uv run --no-sync python -m coarse_world.map_png ../runs/passive-137 --step 96 --out ../runs/passive-137/preview-96.png
```

The first Python command runs 192 steps and writes raw checkpoints,
configuration, history, budget and a clean final `t192.png`. The second
renders a saved checkpoint. Omit both margin flags for M13. The earlier
`--margins` trial alone permits thermal support near active contacts and
can close narrow seaways. Neither experiment changes the datum, crust
thickness, plate motion or water threshold. Start from step zero because
old checkpoints lack thermal history.

## Model

Continental extension already thins the crust. Ocean cooling already
lowers parts of the continental edge through the 5 × 5 support kernel.
The experiment adds a limited interval of buoyancy where recent thinning
and actual breakup coincide. All times are model time units. Magnitudes
and length scales are hypotheses for review.

* `rift_heat` estimates the fraction recently exposed by stretching.
  A donor serving fractional demand D gets (old + D)/(1 + D).
  The previously confirmed and expressed fractions dilute by 1/(1 + D).
  Splits sample the existing donor weights. Surviving IDs carry these
  fields. Repair samples and new floor start cold, repair donors stay
  cold, and displaced columns lose their thermal history. Added shortening
  dilutes the fractions by the old share of the column. They cool with
  an e-folding time of 75, as in the ocean model.
* Actual breakup confirms nearby heat via wrapped eight-neighbor paths
  through same-plate continental samples with at least 0.01 recent heat.
  A cosine taper ends at the broad donor kernel's 27-cell reach.
  `margin_heat` keeps the larger of the old and newly confirmed shares.
  `last_rupture` records the winning step, zero without an event and −1
  for mixed split inheritance. The owner restriction can miss the
  opposite flank of one-sided breakup.
* `expressed_heat` relaxes toward confirmed heat over six time units.
  With `--passive-only` each step also multiplies this response by the
  local supported fraction of quiet samples. Quiet samples have one
  owner in a five-cell square and no opening, collision load, trench,
  belt or arc forcing. Renewed activity suppresses expression while
  underlying heat decays. Quiet rock can recover remaining support.
* `margin_support_m` is 2,600 m times the expressed fraction under
  the same regional support kernel as the base elevation. Adjacent
  ocean or repair cells can feel it without carrying heat. This heuristic
  returns toward M13, so it cannot create permanent additional subsidence
  below the existing thickness equilibrium.

## Evaluation

```bash
uv run --no-sync pytest -q --tb=short
bash tests/margin_run.sh ../runs/m14-replay
```

The batch needs the saved M13 checksum manifest and traction worlds
at `../runs/m13/`. It checks all four seeds specified in
`tests/margin_plan.json`. To run only the paired controlled rift and
failed-rift control, use a fresh path with
`uv run --no-sync python tests/margin_fixture.py ../runs/rift-check`.
The decisions, sampling rules and full map set are in
`../runs/m14/decision.md`, `methods.md` and `maps.csv`.
