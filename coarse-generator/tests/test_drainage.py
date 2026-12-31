import numpy as np
import pytest

from coarse_world.drainage import route


def strip(nested=False):
    row = [-3, 5, -2, 2, 1, 6, 5, 4, 3] if nested else [-3, 4, -2, 1, 6, 5, 4, 3, 2]
    h = np.array(row) + np.array([[.2], [0], [.3]])
    return h, np.indices(h.shape)[1] == 0


@pytest.mark.parametrize("shape", [(11, 11), (9, 16)])
def test_crossings_and_shift(shape):
    h = np.random.default_rng(0).uniform(4, 5, shape)
    h[0, 0] = -1
    h[0, -1] = h[-1, 0] = h[-1, -1] = 1
    before = h.copy()
    seeds = h < 0
    a = route(h, 0, seeds)
    np.testing.assert_array_equal(before, h)
    for at in [(0, -1), (-1, 0), (-1, -1)]:
        assert a["receiver"][at] == 0
    assert a["runoff"][0, 0] >= 3
    assert a["runoff"][0, 0] + a["loss"].sum() == h.size-1

    def shift(x):
        return np.roll(x, (4, 5), axis=(0, 1))
    b = route(shift(h), 0, shift(seeds))
    sites = shift(np.arange(h.size).reshape(shape))
    for key in ("marine", "runoff", "loss", "lake_depth_m", "overflow"):
        np.testing.assert_array_equal(shift(a[key]), b[key])
    for key in ("receiver", "outlet"):
        np.testing.assert_array_equal(shift(a[key]), sites.ravel()[b[key]])


def test_flats_and_no_marine_boundary():
    h = np.ones((8, 13))
    h[3, 4] = 0
    d = route(h, 0, h == 0)
    assert d["runoff"][3, 4] == h.size-1
    assert (d["outlet"] == 43).all()
    np.testing.assert_array_equal(d["receiver"], route(h, 0, h == 0)["receiver"])
    h.fill(0)
    closed = route(h, 0, h > 0)
    assert not closed["marine"].any()
    assert closed["loss"].sum() == h.size
    assert np.unique(closed["outlet"]).size == 1


def test_spill_and_open_sill():
    h, seeds = strip()
    dry, wet = [route(h, 0, seeds, loss) for loss in (6, 1)]
    for d in dry, wet:
        assert not d["marine"][1, 2]
        assert d["spill_m"][1, 1] == 4
        assert d["marine"].flat[d["spill_to"][1, 1]]
        assert d["runoff"][d["marine"]].sum() + d["loss"].sum() == 24
    assert dry["outlet"][1, 2] == 11 and not dry["overflow"].any()
    assert wet["overflow"][1, 1] == 6 and wet["loss"].sum() == 6
    assert wet["marine"].flat[wet["outlet"][1, 2]]
    h[1, 1] = 0
    assert route(h, 0, seeds)["marine"][1, 2]


def test_nested():
    h, seeds = strip(True)
    separate, merged, spilling = [route(h, 0, seeds, loss) for loss in (6, 2, 1)]
    assert separate["basin"][1, 2] != separate["basin"][1, 4]
    assert merged["basin"][1, 2] == merged["basin"][1, 4]
    assert merged["loss"].sum() == 15 and not merged["overflow"].any()
    assert spilling["overflow"].sum() == 6
    assert spilling["lake_depth_m"][1, 4] == 4


@pytest.mark.parametrize("shape", [(10, 10), (13, 17)])
def test_seeded_marine_wrap(shape):
    h = np.ones(shape)
    h[0, 0] = h[0, -1] = h[-1, 0] = h[-1, -1] = -2
    h[2:6, 2:7] = -3  # even a larger, deeper pocket is not designated
    seeds = np.zeros(shape, bool)
    seeds[0, 0] = True
    d = route(h, 0, seeds)
    np.testing.assert_array_equal(d["marine"], h == -2)
