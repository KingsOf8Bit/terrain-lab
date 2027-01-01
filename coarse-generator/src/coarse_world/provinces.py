"""Optional upper-crust properties carried with the surface history."""
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree


def bank_spread(supply, state):
    """Partition the emplacement target across steep oceanic faces.

    Simultaneous pair exchange. Each face takes at most 1/8 of the
    difference, so the update is convex and preserves total target.
    """
    ocean = state.crust_type == 0
    out = supply.copy()
    for axis in (0, 1):
        edge = ocean & np.roll(ocean, 1, axis)
        edge &= state.plate_id == np.roll(state.plate_id, 1, axis)
        jump = supply - np.roll(supply, 1, axis)
        flux = edge * np.sign(jump) * np.maximum(abs(jump)-1200., 0.) / 8.
        out += np.roll(flux, -1, axis)-flux
    return out


def mantle(grid, site_id, step, *, hotspot=False, plateau=False):
    """Isolated test sources. Fixed mantle coordinates, regardless of carrier."""
    z, x = np.divmod(site_id, grid.nx)
    dx, dz = grid.displacement(x-grid.nx//3, z-grid.nz//2)
    radius = np.hypot(dx, dz)*grid.cell_blocks/1000
    target = np.zeros(grid.shape)
    if hotspot and step <= 48:
        target += 8500.*np.exp(-.5*(radius/9.)**2)*(radius<27.)
    if plateau and 9 <= step <= 24:
        target += 5500.*np.clip((66.-radius)/20., 0., 1.)
    return target


class Structure:
    """Freeze cross-strike layer position on first significant shortening."""

    def __init__(self, grid, folds, subsidence):
        self.grid = grid
        self.fields = {}
        if folds:
            self.fields.update(fold_normal_rad=np.zeros(grid.shape),
                               fold_phase=np.zeros(grid.shape),
                               fold_step=np.zeros(grid.shape, np.int32))
        if subsidence:
            self.fields["subsidence_m"] = np.zeros(grid.shape)

    def advance(self, old, state, motion, trace, keep, target):
        for a in self.fields.values():
            saved = a[keep]
            a.fill(0)
            a[target] = saved
        if "fold_step" in self.fields:
            self._shorten(old, state, motion, trace)
        sag = self.fields.get("subsidence_m")
        if sag is not None:
            # Slow flexure outside loaded belts, plus differential settling
            # on thinned continental margins. Both stop at finite deflection.
            load = gaussian_filter(state.uplift_m, 35000/self.grid.cell_blocks, mode="wrap")
            root = state.thickness_m-state.uplift_m/.14
            thin = np.clip((37500.-root)/4000., 0., 1.)
            edge = gaussian_filter(thin*state.crust_type, 12000/self.grid.cell_blocks, mode="wrap")
            equilibrium = state.crust_type*(.6*np.maximum(load-state.uplift_m, 0.)+310.*edge)
            sag += -np.expm1(-motion.dt/48.)*(equilibrium-sag)
        return sag

    def _shorten(self, old, state, motion, trace):
        f = self.fields
        fresh = (trace["thickening_m"] >= 100) & (f["fold_step"] == 0)
        src = trace["loss_cause"] == 1
        if not fresh.any() or not src.any():
            return
        # Destination positions of continental collisions, source normals.
        z,x = np.where(src)
        vx,vz = motion.velocity_xz[old.plate_id[src]].T
        centres = np.column_stack(self.grid.index(x+vx, z+vz))
        # Sort by invariant parcel ID so cutting the map doesn't reorder ties.
        order = np.argsort(old.crust_id[src])
        tree = cKDTree(centres[order], boxsize=self.grid.shape)
        points = np.argwhere(fresh)
        dist, indices = tree.query(points, k=2)
        distance, idx = dist[:,0], indices[:,0]
        ties = dist[:,0] == dist[:,1]
        if ties.any():
            # Tree traversal order changes across cuts. Choose the smallest
            # losing ID among all equally close integer sites.
            groups = tree.query_ball_point(points[ties], distance[ties]+1e-9)
            idx[ties] = [min(group) for group in groups]
        use = distance*self.grid.cell_blocks <= 60_000
        j = order[idx[use]]
        delta = points[use]-centres[j]
        dx,dz = self.grid.displacement(delta[:,1],delta[:,0])
        nx,nz = (trace[k][src][j] for k in ("normal_x","normal_z"))
        cell = tuple(points[use].T)
        f["fold_normal_rad"][cell] = np.arctan2(nz,nx)
        f["fold_phase"][cell] = 2*np.pi*(dx*nx+dz*nz)*self.grid.cell_blocks/18_000
        f["fold_step"][cell] = state.step

    def exposure(self, cut, sediment, lava):
        if "fold_step" not in self.fields:
            return None
        substrate_cut = cut if lava is None else cut-lava.cut
        cover = sediment if lava is None else sediment+lava.stock
        # Opposite limbs expose alternating beds. Cut into the next
        # lithology after 350 m, and suppress contrast beneath cover.
        phase = self.fields["fold_phase"] + np.pi*substrate_cut/350.
        contrast = np.tanh(3.*np.cos(phase))
        exposed = (self.fields["fold_step"] > 0)*np.exp(-cover/25.)
        return np.exp(1.55*contrast*exposed)
