"""Fixed x extent. Sample the same initial provinces before evolving at native pitch."""
from dataclasses import replace
import json

import numpy as np
from scipy.ndimage import zoom

from .grid import Grid


def grids(nx, nz, fixed):
    if not fixed:
        grid = Grid(nx, nz)
        return grid, grid, 1.
    if nx < 512 or (nz * 512) % nx:
        raise ValueError("fixed extent requires nx >= 512 and integral reference height nz*512/nx")
    scale = nx/512
    return Grid(512, nz*512//nx), Grid(nx, nz, 1_335_840/nx), scale


def sample(field, scale, order=0):
    return zoom(field, scale, order=order, mode="grid-wrap", grid_mode=True)


def refine(grid, scale, state, drive, origins, massifs):
    """Nearest whole material columns, new unique IDs. Interpolate the forcing."""
    for k in origins:
        origins[k] = sample(origins[k], scale)
    ids = np.arange(np.prod(grid.shape)).reshape(grid.shape)

    def signal(a):
        if a is not None:
            return sample(a.reshape(state.plate_id.shape), scale, 1).ravel()

    if massifs:
        massifs.fabric = signal(massifs.fabric)
        massifs.pitch = grid.cell_blocks
    a = drive.arcs
    retreat = signal(a.retreat)
    arcs = replace(a, width=a.width*scale, offset=a.offset*scale,
                   supply_m=signal(a.supply_m), permeability=signal(a.permeability),
                   retreat=None if retreat is None else retreat*scale)
    state = replace(state, **{k: sample(v, scale) for k,v in vars(state).items()
                              if k not in ("step","crust_id")}, crust_id=ids)
    return state, replace(drive, sampling_scale=scale, arcs=arcs, site_id=ids.copy(),
                          ridge_thickness_m=sample(drive.ridge_thickness_m, scale, 1),
                          ridge_quadrature=signal(drive.ridge_quadrature))


def schedule(args, parent, scale):
    """Replay a split-free integer history. Bound cumulative phase error to half a cell."""
    saved = json.loads(args.motion_history.read_text())
    if any(saved["args"][k] != v for k,v in (("seed", args.seed), ("nx",parent.nx),
                                              ("nz",parent.nz))) or saved["pitch"] != parent.cell_blocks:
        raise ValueError("motion history must match seed and reference grid")
    if any(e["kind"] == "split" for e in saved["events"]):
        raise ValueError("cannot replay splits on different parcels")
    if len(saved["states"]) <= args.steps:
        raise ValueError("short motion history")
    velocity = np.array([r["velocity_xz"] for r in saved["states"][:args.steps+1]])
    path = np.floor(velocity.cumsum(axis=0)*scale+.5).astype(int)
    # Use the reference velocity for *all* normal-motion decisions.
    # Different rounding phases can give co-moving plates unequal shifts.
    return velocity, np.diff(path, axis=0, prepend=np.zeros_like(path[:1]))
