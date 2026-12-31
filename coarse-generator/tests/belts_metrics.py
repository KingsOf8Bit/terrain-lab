"""Spatial screens for M17. Grid offsets and window operators are periodic."""
import numpy as np
from scipy import ndimage

from coarse_world.drainage import route


def streaks(signal, land, diagonal=False):
    """Six or more consecutive samples 30 m above both transverse neighbours."""
    mask = np.zeros_like(land)
    for dz, dx in ([(1, 1), (1, -1)] if diagonal else [(0, 1), (1, 0)]):
        cross = np.maximum(np.roll(signal, (dx, -dz), (0, 1)),
                           np.roll(signal, (-dx, dz), (0, 1)))
        line = land & (signal-cross > 30)
        ends = np.logical_and.reduce([np.roll(line, (dz*i, dx*i), (0, 1)) for i in range(6)])
        for i in range(6):
            mask |= np.roll(ends, (-dz*i, -dx*i), (0, 1))
    return mask


def crop_centre(d):
    mask = streaks(d["cut_m"]-d["sediment_m"], ~d["marine"])
    density = ndimage.uniform_filter(mask.astype(float), 65, mode="wrap")
    return np.unravel_index(density.argmax(), density.shape)


def reduce4(h):
    nz, nx = h.shape
    return h.reshape(nz//4, 4, nx//4, 4).mean(axis=(1, 3))


def ranges(h, mask):
    def span(a, n):
        return (ndimage.maximum_filter(a, n, mode="wrap")
                - ndimage.minimum_filter(a, n, mode="wrap"))
    # A pass through a range can be hidden by steep regional tilt.
    # Measure local departure from the regional trend as well as full span.
    def detail(a, scale):
        return abs(a-ndimage.gaussian_filter(a, scale, mode="wrap"))
    low = reduce4(h)
    region = reduce4(mask) >= .75
    return dict(high=mask.sum(), span5=np.median(span(h, 5)[mask]),
                span11=np.median(span(h, 11)[mask]),
                detail=np.median(detail(h, 4)[mask]),
                coarse_span=np.median(span(low, 3)[region]),
                coarse_detail=np.median(detail(low, 1)[region]))


def plane(deg, shape=(79, 99)):
    angle = np.radians(deg)
    z, x = np.indices(shape)
    h = 5000.-50*(x*np.cos(angle)+z*np.sin(angle))
    h[[0, -1]] = -1.e4
    h[:, [0, -1]] = -1.e4
    return h, h == -1.e4


def directions(deg, facets):
    h, seed = plane(deg)
    d = route(h, -9900., seed, facets=facets)
    z, x = np.array(h.shape)//2
    i = z, x
    vec, step = np.zeros(2), np.zeros(2)
    w = d["secondary_share"][i] if facets else 0.
    for name, fraction in (("receiver", 1-w), ("secondary", w)):
        if fraction:
            link = np.unravel_index(d[name][i], h.shape)-np.asarray(i)
            vec += fraction*link/np.linalg.norm(link)
            step += fraction*link
    return dict(deg=deg, facets=facets, unit_deg=np.degrees(np.arctan2(*vec)),
                step_deg=np.degrees(np.arctan2(*step)), share=w,
                centre=d["runoff"][i], peak=d["runoff"][seed].max())


def notch(facets, channel_cells, width):
    """A one-cell nick on a plane can steer a much longer trench downstream."""
    from dataclasses import replace
    from coarse_world.fluvial import Parameters, evolve
    from coarse_world.grid import Grid

    g = Grid(64, 30)
    x = np.indices(g.shape)[1]
    rock = 50.*(62-x)
    rock[:, 0] = rock[:, -1] = -50
    rock[15, 17] -= 26
    seeds = rock < 0
    p = replace(Parameters.suspended(), diffusivity=54000., valley_width=width)
    h = rock.copy()
    for step in range(81):
        d = route(h, 0., seeds, facets=facets, channel_cells=channel_cells)
        if step in (0, 20, 40, 80):
            net = rock-h
            # Exclude the initial nick, wrap and either end of the ramp.
            diff = net[15] - np.maximum(net[14], net[16])
            metrics = dict(contrast=diff[20:50].mean(), runoff=np.median(d["runoff"][15, 20:50]),
                           marked=(diff[20:50] > 30).sum())
            yield step, metrics, dict(rock=rock, height=h.copy(), **d)
        if step < 80:
            cut, sediment, _ = evolve(g, h, 0., d, h*0, 1., p)
            h += sediment-cut
