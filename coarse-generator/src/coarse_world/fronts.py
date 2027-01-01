"""Subcell frontal offsets and parcel-bound volcanic supply variation."""
from dataclasses import replace

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree


def configure(grid, arcs, seed, curved, centres, setback=False):
    def field(stream, scale):
        rng = np.random.default_rng([seed, 20, stream])
        a = gaussian_filter(rng.standard_normal(grid.shape), scale, mode="wrap")
        return ((a-a.mean())/max(a.std(), 1e-10)).ravel()

    retreat = 2.15*np.tanh(field(0, 8.)) if curved else None
    if setback:
        # Keep the trench centre clear of the material mask, even where
        # a nearly axial contact would clip the inside of a bend.
        retreat = -1.4 + 2.25*np.sin(.65*field(0, 8.) + .65*field(2, 4.5))
    return replace(arcs, retreat=retreat,
                   permeability=field(1, 4.5)-centres if centres is not None else None)


def fit(grid, x, z, nx, nz, down, up, retreat, scale=1.):
    """Smooth positions only across similarly oriented, same-pair contacts."""
    points = np.column_stack((x, z))
    tree = cKDTree(points, boxsize=(grid.nx, grid.nz))
    i, j = tree.query_pairs(8.*scale, output_type="ndarray").T
    valid = (down[i] == down[j]) & (up[i] == up[j]) & (nx[i]*nx[j]+nz[i]*nz[j] > .5)
    i, j = i[valid], j[valid]
    i, j = np.r_[i, j], np.r_[j, i]
    dx, dz = grid.displacement(x[j]-x[i], z[j]-z[i])
    w = np.exp(-(dx*dx+dz*dz)/(18.*scale**2))

    def total(v):
        return np.bincount(i, weights=w*v, minlength=len(x))

    a, b = nx+total(nx[j]), nz+total(nz[j])
    length = np.hypot(a, b)
    a, b = a/length, b/length
    # Project onto the local mean contact plane. The undulation is fixed
    # to geographic sites, so a stationary boundary does not flicker.
    mean = (total(dx)*a+total(dz)*b)/(1+total(1.))
    return a, b, np.clip(mean, -.8*scale, .8*scale)+retreat
