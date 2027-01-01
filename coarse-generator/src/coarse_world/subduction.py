"""Instantaneous relief from converging contacts with an oceanic slab."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Subduction:
    trench_depth_m: float = 1600
    trench_offset: float = 3
    trench_width: float = 1.5
    belt_height_m: float = 1800
    belt_offset: float = 10
    belt_width: float = 4

    def __post_init__(self):
        if not all(np.isfinite(v) and v > 0 for v in vars(self).values()):
            raise ValueError("subduction amplitudes, offsets and widths must be positive and finite")


def _ribbon(grid, state, x, z, offset_x, offset_z, plate, continental, width, height=None):
    """Strongest local Gaussian, restricted to its own material and plate."""
    field = np.zeros(grid.shape)
    radius = min(int(np.ceil(3 * width)), max(grid.shape))
    u = np.arange(-radius, radius + 1)
    dz, dx = np.meshgrid(u, u, indexing="ij")
    dx, dz = dx.ravel(), dz.ravel()
    # Stamp nearby cells in small batches. Round the displacement, not the
    # absolute coordinate, so changing the export cut cannot change a tie.
    for start in range(0, x.size, 128):
        batch = slice(start, start + 128)
        cx, cz = offset_x[batch, None], offset_z[batch, None]
        ix = np.floor(cx).astype(int) + dx
        iz = np.floor(cz).astype(int) + dz
        dist2 = (ix - cx)**2 + (iz - cz)**2
        index = grid.index(x[batch, None] + ix, z[batch, None] + iz)
        keep = ((state.plate_id[index] == plate[batch, None]) &
                (state.crust_type[index] == continental) & (dist2 <= (3 * width)**2))
        values = np.exp(-.5 * dist2[keep] / width**2)
        if height is not None:
            values *= height[batch][np.nonzero(keep)[0]]
        np.maximum.at(field, (index[0][keep], index[1][keep]), values)
    return field



def swept_slabs(grid, old, forcing):
    """Authorize old ocean columns by relative sweep, before computing arrivals.

    In each overriding frame, integrate area by whole translated cell squares.
    A source contributes once if its endpoint is inside the old upper mask.
    This union handles diagonal corners without counting two incident faces.
    Return ordered (flat source, upper owner) keys for junction resolution.
    """
    from .boundaries import MIN_NORMAL, normal_motion

    p = old.plate_id
    delta = forcing.velocity_xz
    radius = int(np.max(np.ptp(delta, axis=0)))
    # A column farther than the largest relative step cannot cross a face.
    edge = np.zeros_like(p, bool)
    for r in range(1,radius+1):
        for axis in (0,1):
            for sign in (-1,1):
                edge |= p != np.roll(p,sign*r,axis)
    # Include corners of the square stencil, even for one-cell tips.
    if radius:
        horizontal = edge.copy()
        for r in range(1,radius+1):
            edge |= np.roll(horizontal,r,0) | np.roll(horizontal,-r,0)
    z,x = np.where(edge & (old.crust_type==0))
    a = p[z,x]
    keys = []
    for b, v in enumerate(delta):
        dx,dz = (delta[a]-v).T
        target = grid.index(x+dx,z+dz)
        valid = (p[target]==b) & (a!=b)
        mixed = old.crust_type[target]==1
        if forcing.arcs is None:
            valid &= mixed
        else:
            age = forcing.arcs.mean_age
            valid &= mixed | (age[a]>age[b]) | ((age[a]==age[b]) & (a>b))
        if not valid.any():
            continue
        tz,tx = (i[valid] for i in target)
        down = a[valid]
        speed,_,_ = normal_motion(grid,p,forcing.physical_velocity,tz,tx,
                                  down,np.full_like(down,b))
        src = z[valid]*grid.nx+x[valid]
        keys.append(src[speed>MIN_NORMAL]*len(delta)+b)
    return np.concatenate(keys) if keys else np.empty(0,dtype=int)


def apply(grid, old, new, lost, closing, contact, forcing, arrivals, trace, sweep):
    tz, tx, winner, speed, nx, nz = contact
    settings, arcs = forcing.subduction, forcing.arcs
    sub = np.zeros(grid.shape, dtype=bool)
    arc = np.zeros_like(sub)
    if settings is not None:
        key = np.flatnonzero(lost)*len(forcing.velocity_xz) + winner
        slab = np.isin(key,sweep)
        continent = new.crust_type[tz, tx] == 1
        if arcs is not None:
            arc[lost] = slab & ~continent & (arrivals[tz, tx] == 2)
        sub[lost] = (slab & continent) | arc[lost]
    active = sub[lost]
    if settings is not None and forcing.face_relief:
        active_faces(grid, new, forcing)
    else:
        relief(grid, new, forcing, tx[active], tz[active], nx[active], nz[active],
               old.plate_id[sub], winner[active], arc[lost][active])
    if trace is not None:
        trace["ocean_ocean_sources"] = arc
        # Index by losing source so multi-way overlaps keep every polarity.
        for key, values in [("downgoing_plate", old.plate_id[sub]),
                            ("overriding_plate", winner[active]),
                            ("subducted_id", old.crust_id[sub])]:
            layer = np.full(grid.shape, -1, dtype=np.int64)
            layer[sub] = values
            trace[key] = layer
        for key, values in [("closing_speed", speed), ("normal_x", nx), ("normal_z", nz)]:
            layer = np.zeros(grid.shape)
            layer[lost] = values
            trace[key] = layer
    return sub, arc


def relief(grid, state, forcing, x, z, nx, nz, down, up, arc):
    """Shared elevation response to either overlap events or active faces."""
    settings, arcs = forcing.subduction, forcing.arcs
    state.trench_m.fill(0)
    state.belt_m.fill(0)
    state.arc_m.fill(0)
    if not x.size:
        return
    scale = forcing.sampling_scale
    shift = 0.
    if arcs is not None and arcs.retreat is not None:
        from .fronts import fit
        nx, nz, shift = fit(grid, x, z, nx, nz, down, up, arcs.retreat[forcing.site_id[z, x]], scale)
    trench = shift-settings.trench_offset
    state.trench_m[:] = -settings.trench_depth_m * _ribbon(
        grid, state, x, z, trench * nx, trench * nz,
        down, 0, settings.trench_width)
    mixed = ~arc
    if mixed.any():
        belt = np.broadcast_to(shift, x.shape)[mixed]+settings.belt_offset
        state.belt_m[:] = settings.belt_height_m * _ribbon(
            grid, state, x[mixed], z[mixed], belt * nx[mixed],
            belt * nz[mixed], up[mixed], 1, settings.belt_width)
        if arcs is not None and arcs.mainland:
            # The existing transient belt remains tectonic support. Only
            # external magma enters construction. Inherited pathways lie
            # on the overriding continent inside the active belt.
            zone = state.belt_m > 0
            fabric = arcs.permeability[state.crust_id[zone] % zone.size]
            envelope = state.belt_m[zone]/settings.belt_height_m
            threshold, span = arcs.mainland_window
            state.arc_m[zone] = 1750.*envelope**2*np.clip((fabric-threshold)/span, 0., 1.)**2
    if arc.any():
        supply = arcs.supply_m[forcing.site_id[z[arc], x[arc]]]
        front = np.broadcast_to(shift, x.shape)[arc]+arcs.offset
        width = arcs.width if arcs.permeability is None else 3.8*scale
        if arcs.permeability is not None:
            supply = np.minimum(5600., supply*1.65)
        oceanic = _ribbon(
            grid, state, x[arc], z[arc], front * nx[arc], front * nz[arc],
            up[arc], 0, width, supply)
        if arcs.permeability is not None:
            # Broader feeding zone, focused where inherited pathways permit.
            # Sample at the parcel birth site so favourable patches move
            # with the upper plate and gaps remain across repeated updates.
            zone = oceanic > 0
            fabric = arcs.permeability[state.crust_id[zone] % zone.size]
            oceanic[zone] *= np.clip(.5+1.4*fabric, 0., 1.)
        if arcs.bank_spread:
            from .provinces import bank_spread
            oceanic = bank_spread(oceanic, state)
        state.arc_m[:] += oceanic


def active_faces(grid, state, forcing):
    """Resolve relief from post-transport faces without any deletion of IDs."""
    from .boundaries import MIN_NORMAL, normal_motion

    plates, rock = state.plate_id, state.crust_type
    contacts = []
    for dx,dz in ((1,0),(0,1)):
        a = np.where(plates != np.roll(plates, (-dz,-dx), axis=(0,1)))
        b = grid.index(a[1]+dx,a[0]+dz)
        ocean = (rock[a]==0) & (rock[b]==0)
        a_down = rock[a]<rock[b]
        if forcing.arcs is not None:
            age = forcing.arcs.mean_age
            va, vb = age[plates[a]], age[plates[b]]
            a_down |= ocean & ((va>vb) | ((va==vb) & (plates[a]>plates[b])))
        valid = (rock[a]!=rock[b]) | (ocean & (forcing.arcs is not None))
        z,x = [np.where(a_down,j,i) for i,j in zip(a,b)]
        down = np.where(a_down,plates[a],plates[b])
        up = plates[z,x]
        speed,nx,nz = normal_motion(grid, plates, forcing.physical_velocity,z,x,down,up)
        use = valid & (speed > MIN_NORMAL)
        contacts.append([v[use] for v in (x,z,nx,nz,down,up,ocean)])
    relief(grid,state,forcing,*(np.concatenate(pair) for pair in zip(*contacts)))
