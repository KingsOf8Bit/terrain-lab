"""M17 directional, watershed, sediment and support invariants."""
from dataclasses import replace

import numpy as np
import pytest

from belts_metrics import directions, plane
from coarse_world.drainage import route
from coarse_world.fluvial import Parameters, evolve
from coarse_world.grid import Grid
from coarse_world.massifs import Massifs
from coarse_world.tectonics import controlled_rift
from test_drainage import strip
from test_surface_followup import floor_case, linked_case


@pytest.mark.parametrize("angle", [-163, -95, -75, -45, -1, 0, 15, 30, 45, 56, 85, 90, 123, 159])
def test_plane(angle):
    metrics = directions(angle, True)
    assert metrics["unit_deg"] == pytest.approx(angle, abs=1e-9)
    assert abs(metrics["step_deg"]-angle) < 4.2
    if angle == 30:
        assert directions(angle, False)["unit_deg"] == 45


@pytest.mark.parametrize("shape", [(48, 48), (36, 52)])
@pytest.mark.parametrize("channel", [0, 20])
def test_split_water_and_load_at_both_cuts(shape, channel):
    h, seeds = plane(30, shape)
    grid = Grid(*shape[::-1])
    p = replace(Parameters.suspended(), settling_fraction=0., diffusivity=0.)
    h.flags.writeable = False

    def solve(a, sites):
        d = route(a, -9900., sites, facets=True, channel_cells=channel)
        parts = {}
        cut, stock, b = evolve(grid, a, -9900., d, a*0, 1., p, details=parts)
        assert abs(b["residual"]) < 1e-7 and b["offshore"] > 0
        # Independent reverse gather of delivery to a subset of the mouths.
        from coarse_world.drainage import batches
        r, s, w = [d[k].ravel() for k in ("receiver", "secondary", "secondary_share")]
        mask = sites.copy()
        mask[::2] = False
        fraction = mask.ravel().astype(float)
        for i in reversed(list(batches(r, s))):
            fraction[i] = (1-w[i])*fraction[r[i]]+w[i]*fraction[s[i]]
        assert d["runoff"][mask].sum() == pytest.approx(fraction[~sites.ravel()].sum())
        assert parts["delivery"][mask.ravel()].sum() == pytest.approx(fraction@cut.ravel())
        return dict(d, cut=cut, stock=stock)

    a = solve(h, seeds)
    assert 0 < a["secondary_share"][3, 3] < .5
    if channel:
        confined = (a["runoff"] >= channel) & ~a["marine"]
        assert confined.any() and not a["secondary_share"][confined].any()
    # A bifurcation at the last corner. Both links wrap in x, one also in z.
    def move(field):
        return np.roll(field, (-4, -4), axis=(0, 1))
    b = solve(move(h), move(seeds))
    assert b["receiver"][-1, -1] == 0
    assert b["secondary"][-1, -1] == h.size-shape[1]
    ids = move(np.arange(h.size).reshape(shape))
    for k in ("receiver", "secondary", "outlet"):
        np.testing.assert_array_equal(move(a[k]), ids.ravel()[b[k]])
    for k in ("runoff", "secondary_share", "cut", "stock"):
        np.testing.assert_allclose(move(a[k]), b[k], atol=1e-10)


@pytest.mark.parametrize("channel", [0, 50])
def test_lakes_unchanged_on_same_bed(channel):
    h, seeds = strip()
    for terrain, sites in [floor_case((15, 16)), linked_case((16, 16)), (h, seeds)]:
        for loss in (6., 1.):
            ref = route(terrain, 0., sites, loss)
            d = route(terrain, 0., sites, loss, facets=True, channel_cells=channel)
            for k in ("receiver", "basin", "outlet", "marine", "lake_depth_m",
                      "spill_m", "spill_to", "overflow", "loss"):
                np.testing.assert_array_equal(ref[k], d[k])
            split = d["secondary_share"] > 0
            assert not split[d["loss"] > 0].any()
            np.testing.assert_array_equal(d["basin"][split],
                                          d["basin"].ravel()[d["secondary"][split]])
            grid = Grid(*terrain.shape[::-1])
            _, s, row = evolve(grid, terrain, 0, d, terrain*0, 1,
                               replace(Parameters.suspended(), loss=loss))
            assert abs(row["residual"]) < 1e-7
            if terrain.shape == (15, 16) and loss == 6:
                np.testing.assert_allclose(s[3:8, 3:8], row["lakes"]/25)
    assert not d["marine"][1, 2] and d["overflow"].sum() > 0
    h[1, 1] = 0
    assert route(h, 0., seeds, facets=True, channel_cells=channel)["marine"][1, 2]


@pytest.mark.parametrize("grid", [Grid(48, 48), Grid(52, 28)])
def test_massifs_move_with_crust_and_preserve_highland_support(grid):
    state, _ = controlled_rift(grid)
    fabric = Massifs(grid, 2026)
    state.crust_type[:] = 1
    state.uplift_m[:] = 2400.
    state.uplift_m[:, :3] = 0.
    state.crust_type[3] = 0
    base = np.full(grid.shape, 3200.)
    base[0] = -1.
    base[1] = 800.
    relief = fabric.relief(state, base, 100.)
    half = Massifs(grid, 2026, replace(fabric.p, strength=.5))
    np.testing.assert_array_equal(half.relief(state, base, 100.), .5*relief)
    assert abs(relief.sum()) < 1e-7 and relief.std() > 100.
    assert not relief[:1].any() and not relief[3].any() and not relief[:, :3].any()
    assert np.all(abs(relief) <= state.uplift_m)
    assert (base+relief)[1:].min() >= 700.
    def shift(a):
        return grid.translate(a, 13, -8)
    moved = replace(state, **{k: shift(getattr(state, k))
                              for k in ("crust_id", "uplift_m", "crust_type")})
    np.testing.assert_allclose(fabric.relief(moved, shift(base), 100.), shift(relief))


def test_valley_power_is_local_and_conservative():
    from coarse_world.fluvial import _valley_forcing
    shape = (7, 9)
    empty = np.zeros(shape)
    d = dict(marine=empty.astype(bool), loss=empty.copy(),
             lake_depth_m=empty.copy(), basin=empty.copy())
    power = np.zeros(shape)
    power[0, 0] = 16.
    result = _valley_forcing(power.ravel(), d).reshape(shape)
    assert result[0, 0] == 4 and result[-1, -1] == 1 and result[-1, 0] == 2
    assert result.sum() == 16
    d["marine"][0, 1] = True
    d["lake_depth_m"][-1, -1] = 1.
    d["basin"][1, 0] = 1
    d["loss"][0, -1] = 1.
    result = _valley_forcing(power.ravel(), d).reshape(shape)
    assert result[0, 1] == result[-1, -1] == result[1, 0] == result[0, -1] == 0.
    assert result.sum() == 16 and result.min() >= 0


def test_combined_history_and_frozen_switches(tmp_path, monkeypatch):
    import sys
    from coarse_world.review import main

    def run(name, *flags):
        folder = tmp_path/name
        monkeypatch.setattr(sys, "argv", ["review", "--seed", "2026", "--nx", "48", "--nz", "36",
                                         "--out", str(folder), "--steps", "4", *flags])
        main()
        with np.load(folder/"t4.npz") as f:
            return dict(f)
    modes = ["--massifs", "--facets", "--channel-cells", "50"]
    coupled = [*modes, "--surface", "--suspended", "--creep", "--valley-width"]
    reference = run("rock")
    frozen = run("frozen", *modes, "--drainage")
    alone = run("surface", *coupled)
    both = run("both", *coupled, "--drainage")
    assert np.any(frozen["massif_m"]) and "cut_m" not in frozen
    assert "secondary" not in alone and np.any(both["secondary_share"] > 0)
    np.testing.assert_array_equal(reference["elevation_m"], both["reference_m"])
    np.testing.assert_array_equal(reference["elevation_m"]+frozen["massif_m"], frozen["elevation_m"])
    np.testing.assert_array_equal(frozen["elevation_m"], both["tectonic_m"])
    np.testing.assert_array_equal(both["elevation_m"],
                                  both["tectonic_m"]-both["cut_m"]+both["sediment_m"])
    for k, v in alone.items():
        np.testing.assert_array_equal(v, both[k])


def test_channel_footprint_limits_persistent_trench():
    from belts_metrics import notch
    control = list(notch(False, 0, False))
    candidate = list(notch(True, 50, True))
    assert control[0][1]["contrast"] == candidate[0][1]["contrast"] == 0
    assert control[-1][1]["contrast"] > 50
    assert candidate[-1][1]["contrast"] < 25
    assert candidate[-1][1]["runoff"] > 50


def test_shifted_partial_flow_in_mixed_drainage():
    g = Grid(41, 27)
    h = np.random.default_rng(1103).integers(-20, 60, size=g.shape).astype(float)
    h[1:6, 1:6] = 10
    h[0, 0] = -50
    p = replace(Parameters.suspended(), valley_width=True, diffusivity=54_000.)
    def move(a):
        return g.translate(a, -17, -8)

    def run(a):
        d = route(a, 0., a == -50, facets=True, channel_cells=50)
        cut, placed, ledger = evolve(g, a, 0., d, a*0, 1., p)
        assert abs(ledger["residual"]) < 1e-7
        assert d["secondary_share"].max() > 0
        assert d["overflow"].max() > 0 and d["loss"].sum() > 0
        return dict(d, cut=cut, placed=placed)
    d, shifted = run(h), run(move(h))
    ids = move(np.arange(h.size).reshape(h.shape))
    for key in ("receiver", "secondary", "outlet", "basin", "spill_to"):
        v = shifted[key]
        np.testing.assert_array_equal(move(d[key]), np.where(v < 0, -1, ids.ravel()[v]))
    for key in ("marine", "secondary_share", "runoff", "loss", "overflow", "cut", "placed"):
        np.testing.assert_allclose(move(d[key]), shifted[key], atol=1e-10)
