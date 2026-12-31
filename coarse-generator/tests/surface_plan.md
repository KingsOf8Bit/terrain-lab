# M16 checks

Compare saved M15 creep 2026, 1103, and short 2026, at 512², t192,
fixed per-seed datum, traction without margins. Preserve all three. Repeat
M15 with sediment provenance probes and full-interval connectivity checks.
Hold forcing and initial rock fixed. Check all saved common fields.

1. On 1103 t192, move cuts by (133,257). Expect identical terminals after
   transforming indices. M15 changes 4,556 destinations and 82 links within
   one lake, despite different pit heights. Check its deepest cell and
   distinguish internal paths from changes to delivered marine water.
2. On a level 5² depression with stepped rim, expect the same sediment field
   after moving the cut. M15 allocates 114 vs 111 m to different individual
   pixels. Check local symmetry and closure, and equal-sill and nested cases.
3. Check the 2026 t96 and 1103 t24 closures, the M15 t160 isolation spike
   (252 versus half-step maximum 17), and the 2026 (275,239) outlet
   (2,576 versus 1,590). Expect no dry sills carrying seawater, no closed
   passage without elevation support, and interpretable paired intervals.
   Follow rock IDs and sediment sources, reconstruct sea masks and compare
   before and after each full interval. Test the effect of timestep on
   outlets, coastal access, stock and runtime. Do not assume closure alone
   is a failure.
4. Verify M15 motion and fixture budgets independently. Check survivor
   offsets, lost sediment, both wrap cuts, and sediment sources and sinks.
   Do not retune passing processes just to change coverage.
