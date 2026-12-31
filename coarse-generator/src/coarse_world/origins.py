"""Alternative initial geometry. These constructions end at step zero."""
import numpy as np

from .connectivity import wrapped_labels


def weighted_partition(distances, seed):
    """Periodic power cells, balancing additive weights towards unequal sizes."""
    cost = np.asarray(distances)
    n, nz, nx = cost.shape
    rng = np.random.default_rng(seed)
    target = rng.permutation(np.geomspace(.5, 2., n))
    target *= nz*nx / target.sum()
    weights = np.zeros(n)
    # The unweighted first iterate always contains each distinct site.
    # Raster rounding can make the balancing iterations oscillate on
    # tiny grids. Keep the closest viable iterate instead of losing IDs.
    best_error = np.inf
    for _ in range(24):
        plates = np.argmin(cost-weights[:, None, None], axis=0)
        sizes = np.bincount(plates.ravel(), minlength=n)
        error = np.max(abs(sizes-target)/target)
        if sizes.min() > 0 and error < best_error:
            best, best_weights, best_error = plates, weights.copy(), error
        if best_error < .02:
            break
        # Squared distances and areas both scale with pitch squared.
        weights += .32*(target-sizes)

    plates, weights = best, best_weights
    # Strong warps can leave detached pixels on the wrong side of a
    # divide. Keep each largest body, then reclaim only from adjacent
    # bodies, using power distance to arbitrate simultaneous claims.
    for p in range(n):
        labels = wrapped_labels(plates == p, diagonal=False)
        size = np.bincount(labels.ravel())[1:]
        plates[(plates == p) & (labels != 1+size.argmax())] = -1
    while np.any(plates < 0):
        z, x = np.where(plates < 0)
        ids = np.stack((plates[z-1, x], plates[(z+1) % nz, x],
                        plates[z, x-1], plates[z, (x+1) % nx]))
        winner = np.where(ids >= 0, cost[ids, z, x]-weights[ids], np.inf).argmin(axis=0)
        plates[z, x] = ids[winner, np.arange(len(x))]
    return plates.astype(np.int16)


def accrete(grid, seed, sites, x, z, background, reference, labels):
    """Assemble shields with lateral accreted belts and trains of smaller blocks."""
    rng = np.random.default_rng(seed)
    score = np.full(grid.shape, -np.inf)
    source = np.zeros(grid.shape, np.int16)

    def root(cx, cz, radius, strength, tag):
        dx, dz = grid.displacement(x-cx, z-cz)
        value = strength - np.hypot(dx, dz)/radius
        np.copyto(source, tag, where=value > score)
        np.maximum(score, value, out=score)

    for index, (cx, cz, r, angle, small) in enumerate(sites, 1):
        if not small:
            # A pair of overlapping roots makes a broad, asymmetric core.
            root(cx, cz, .78*r, 1., index)
            root(cx+.53*r*np.cos(angle), cz+.53*r*np.sin(angle), .62*r, 1., index)
            count = rng.integers(2, 5)
        else:
            count = 1
        for j in range(count):
            strike = angle + 2*np.pi*j/count + rng.uniform(-.45, .45)
            if small:
                length, width = r*rng.uniform(2.4, 4.), r*rng.uniform(.34, .55)
                start = -.5*length
            else:
                length, width = r*rng.uniform(.75, 1.35), r*rng.uniform(.12, .25)
                start = .46*r
            bend = rng.uniform(-.23, .23)*length
            # Each curved belt has its own strike, taper and segmentation.
            # Wrap each root separately, even on narrow rectangular worlds.
            spacing = width*(2.35 if small else .85)
            steps = max(2, round(length/spacing))
            for t in np.linspace(0., 1., steps+1):
                u = start+t*length
                v = bend*np.sin(np.pi*t)
                a = cx+u*np.cos(strike)-v*np.sin(strike)
                b = cz+u*np.sin(strike)+v*np.cos(strike)
                root(a, b, width*rng.uniform(.7, 1.2), .95-.18*t, -index)

    # Reassign the original buoyancy scores by spatial rank BEFORE the
    # crust threshold. Material area and the entire score distribution
    # are invariant without inspecting the sea datum or final topography.
    order = np.argsort((score+.13*background).ravel())
    result = np.empty_like(reference)
    result.ravel()[order] = np.sort(reference.ravel())
    if labels is not None:
        labels["block_id"] = source
    return result
