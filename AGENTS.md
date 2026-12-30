# AGENTS.md

## Project and scope

This repository is the Python terrain testing project, not the Minecraft mod.
Read `docs/project-brief.md` before changing generator behavior. The brief
describes the long-term design; implement only the milestone requested.

For now, build the standalone coarse generator and its 2D diagnostics.
Keep implementation and tests in `coarse-generator/`. Do not add Terrain
Diffusion, Torch, CUDA, Minecraft integration, or an interactive viewer.

## Geometry and data

- Default to a 512 × 512 coarse grid covering a 1:1 world of
  1,335,840 × 1,335,840 "blocks" (as in it corresponds to that many blocks in Minecraft).
- Keep width and height independently configurable for future aspect ratios.
  Preserve equal horizontal cell spacing; do not stretch the map.
- Store arrays as `(Nz, Nx)`. Wrap both axes, including diagonal corner
  neighbors. Export cuts are not physical boundaries.
- Keep generation, numerical export, and rendering separate. The PNG is
  a preview, not the source elevation data.
- The same seed and configuration must reproduce the numerical arrays
  in the same environment.

## Workflow

Run Python commands from `coarse-generator/` using `uv`.
Put generated artifacts under the repository-root `runs/` directory.
Test wrapping on both square and non-square grids.
At the end of each milestone, report the test command, smoke-test command,
and output paths. Do not commit generated run files.
