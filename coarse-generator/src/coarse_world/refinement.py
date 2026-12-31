"""Subcell transport with a separate translation of the reference frame."""
from dataclasses import replace
import numpy as np

from .tectonics import advance


def _snap(value):
    # Only suppress floating error at a whole-cell crossing. Keep the exact
    # signed balance in the returned residual, even when snapping a release.
    nearest = np.rint(value)
    return np.where(abs(value-nearest) < 1e-12, nearest, value)


def relative_steps(velocity, dt, remainder):
    """Integrate adjacent velocity differences, then reconstruct plate shifts.

    On a constant command interval the gap between each successive speed
    class releases a whole strip when its accumulated width reaches a cell.
    Summing releases in speed order prevents a faster plate ever stepping
    backwards relative to a slower one. A turn can leave signed debt, which
    must be paid back before releasing any more strips in that direction.
    """
    pending = remainder + dt * velocity
    shift = np.zeros_like(velocity, dtype=int)
    common = np.zeros(2, dtype=int)
    for axis in (0, 1):
        order = np.argsort(velocity[:,axis], kind="stable")
        p = pending[order,axis]
        gaps = np.diff(velocity[order,axis])
        released = np.clip(np.floor(_snap(np.diff(p))), 0, np.ceil(dt*gaps)).astype(int)
        offsets = np.r_[0, np.cumsum(released)]
        ref = (len(order)-1)//2
        common[axis] = int(np.trunc(_snap(p[ref])))
        shift[order,axis] = offsets - offsets[ref]
    return shift, common, pending - shift - common


def fractional_step(grid, old, forcing, velocity, dt, remainder, trace=None, *, faces=True):
    """Prescribed schedule without rift decisions. Return signed position errors."""
    velocity = np.asarray(velocity, dtype=float)
    if not 0 < dt <= 1 or not np.all(np.abs(velocity * dt) <= 1):
        raise ValueError("expected a bounded step of at most one cell per axis")
    if old.step == 0:
        old = replace(old, age_steps=old.age_steps.astype(float),
                      deformation_age=old.deformation_age.astype(float))
    shift, common, residual = relative_steps(velocity, dt, remainder)
    # Use world-fixed site fields at the final locations. A change of
    # frame must translate the entire remap, including the filled openings.
    motion = replace(forcing, dt=dt, velocity_xz=shift, command_xz=velocity,
                     face_relief=faces, site_id=grid.translate(forcing.site_id,*-common),
                     ridge_thickness_m=grid.translate(forcing.ridge_thickness_m,*-common))
    new, budget = advance(grid, old, motion, trace)
    if common.any():
        new = replace(new, **{k:grid.translate(a,*common) for k,a in vars(new).items()
                              if k != "step"})
        if trace is not None:
            # Losing IDs and the sweep are indexed on old sources.
            for k in ("arrivals","boundary_type","collision_load_m","thickening_m",
                      "repair","opening","stretched","breakup","first_breakup_step",
                      "gaps","overlaps"):
                trace[k] = grid.translate(trace[k],*common)
    return new, budget, residual
