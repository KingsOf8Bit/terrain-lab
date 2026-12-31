"""Experimental plate coupling across closing continental contacts."""
from dataclasses import replace

import numpy as np

from .boundaries import MIN_NORMAL, normal_motion


def coupled(grid, state, forcing, strength):
    """Least squares compromise between drive and velocity matching.

    Closing continental faces resist relative motion, increasingly so as
    their shortening capacity fills. No constraint across an opening.
    """
    p = state.plate_id
    v = forcing.velocity_xz
    n = len(v)
    matrix = np.eye(n)
    land = state.crust_type == 1
    for axis in (0, 1):
        q = np.roll(p, -1, axis)
        z, x = np.where((p != q) & land & np.roll(land, -1, axis))
        a, b = p[z, x], q[z, x]
        normal, _, _ = normal_motion(grid, p, v, z, x, a, b)
        other = grid.index(x + (axis == 1), z + (axis == 0))
        saturation = np.minimum(1, (state.uplift_m[z, x] + state.uplift_m[other]) / 5600)
        # A 100-face, fully loaded collision couples more strongly than
        # isolated capes. Accumulate pair weights independently of the cut.
        w = strength * (.01 + .05 * saturation) * (normal > MIN_NORMAL)
        for i, j in ((a, b), (b, a)):
            np.add.at(matrix, (i, i), w)
            np.add.at(matrix, (i, j), -w)
    return np.linalg.solve(matrix, v)


def respond(grid, state, forcing, strength, rate=1.):
    if not strength and rate == 1:
        return forcing
    velocity = rate * coupled(grid, state, forcing, strength)
    # Shared low-discrepancy thresholds move equal velocities together.
    # Keep the actual integer motion in all contact and debit calculations.
    phase = ((state.step + .5) * np.sqrt([2., 3.])) % 1
    step = np.floor(velocity + phase).astype(int)
    return replace(forcing, velocity_xz=step)
