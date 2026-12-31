"""Local relative motion at raster contacts, in cells per step."""

import numpy as np

INITIAL, SPREADING, BREAKUP, REPAIR, STRETCHED = range(5)
SOURCES = ["Initial", "Ocean spreading", "Continental breakup", "Numerical repair", "Stretched continent"]
MIN_NORMAL = .25


def normal_motion(grid, plates, velocity, z, x, a, b):
    """Estimate a -> b normal from first moments of the two local plate masks.

    A positive projection means convergence. Reject under-resolved contacts
    and near-tangent motion, including stair steps along a sliding boundary.
    """
    u = np.arange(-6, 7)
    dz, dx = np.meshgrid(u, u, indexing="ij")
    disk = dx**2 + dz**2 <= 36
    dx, dz = dx[disk], dz[disk]
    neighbors = plates[grid.index(x[:, None] + dx, z[:, None] + dz)]
    contrast = (neighbors == b[:, None]).astype(np.int16) - (neighbors == a[:, None])
    nx = (contrast * dx).sum(axis=1)
    nz = (contrast * dz).sum(axis=1)
    length = np.hypot(nx, nz)
    scale = np.where(length >= 45, length, np.inf)
    nx, nz = nx / scale, nz / scale
    vx, vz = (velocity[a] - velocity[b]).T
    return vx * nx + vz * nz, nx, nz


def contacts(grid, old, forcing, dst, lost, gap, best, count):
    """Sample only conflicting trajectories and vacancies on the old partition."""
    plate = old.plate_id
    velocity = forcing.physical_velocity
    z, x = np.where(lost)
    tz, tx = dst[0][lost], dst[1][lost]
    winner = best[tz, tx] % count
    if int(old.step * forcing.dt) % 2:
        winner = count - 1 - winner
    # For slabs use the same pre-step upper coordinates as the sweep.
    vx,vz = forcing.velocity_xz[winner].T
    slab = (old.crust_type[z,x] == 0) & (forcing.subduction is not None)
    speed, nx, nz = normal_motion(grid, plate, velocity, tz-vz*slab, tx-vx*slab,
                                  plate[z, x], winner)
    closing = np.zeros(grid.shape, dtype=bool)
    closing[lost] = speed > MIN_NORMAL
    # For a vacancy, the old occupant's backwards trajectory crosses into
    # another plate. Test that pair for separation before creating rock.
    gz, gx = np.where(gap)
    owner = plate[gz, gx]
    vx, vz = forcing.velocity_xz[owner].T
    peer = plate[grid.index(gx - vx, gz - vz)]
    separation, _, _ = normal_motion(grid, plate, velocity, gz, gx, owner, peer)
    opening = np.zeros(grid.shape, dtype=bool)
    opening[gap] = separation < -MIN_NORMAL
    return closing, opening, (tz, tx, winner, speed, nx, nz)


BOUNDARIES = ["Interior", "Sliding / neutral", "Opening", "Collision",
              "Ocean–continent", "Other convergence", "Repair", "Ocean–ocean"]


def boundary_types(plates, gap, repair, dst, lost, closing, merged, subducted, arc):
    """Map destination events. Stronger physical classifications take priority."""
    edges = np.logical_or.reduce([plates != np.roll(plates, d, axis)
                                  for axis in (0, 1) for d in (-1, 1)])
    result = edges.astype(np.uint8)
    result[gap] = 2
    result[repair] = 6
    for mask, code in [(lost & ~closing, 6), (closing, 5), (merged, 3), (subducted, 4), (arc, 7)]:
        result[dst[0][mask], dst[1][mask]] = code
    return result
