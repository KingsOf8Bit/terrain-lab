"""Initialization independence, raster viability and transport across both cuts."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world.connectivity import wrapped_labels
from coarse_world.continents import assemblies
from coarse_world.grid import Grid
from coarse_world.origins import accrete, weighted_partition
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, advance, initialize, partition


@pytest.mark.parametrize("grid", [Grid(4, 4), Grid(43, 17), Grid(80, 80), Grid(103, 65)])
def test_viable_plates(grid):
    for seed in range(12):
        plates = partition(grid, np.random.SeedSequence(seed), weighted=True)
        areas = np.bincount(plates.ravel())
        assert len(areas) == 8 and areas.min() > 0
        if min(grid.shape) >= 32:
            assert areas.min() >= .04*plates.size
            assert areas.max() >= 3*areas.min()
        for p in range(8):
            assert wrapped_labels(plates == p, diagonal=False).max() == 1


@pytest.mark.parametrize("grid", [Grid(80, 80), Grid(103, 65)])
def test_experiments_are_independent(grid):
    def scores(blocks):
        return assemblies(grid, np.random.SeedSequence(12), 5, 10, hierarchy=True, blocks=blocks)
    np.testing.assert_array_equal(np.sort(scores(True), axis=None), np.sort(scores(False), axis=None))
    opts = Processes(core_offset=.65)
    base, forcing = initialize(grid, 1103, processes=opts)
    labels = {}
    blocks, b = initialize(grid, 1103, processes=opts, blocks=True, labels=labels)
    plates, p = initialize(grid, 1103, processes=opts, weighted_plates=True)
    both, d = initialize(grid, 1103, processes=opts, blocks=True, weighted_plates=True)
    repeat, _ = initialize(grid, 1103, processes=opts, blocks=True, weighted_plates=True)
    for f in (b, p, d):
        np.testing.assert_array_equal(f.velocity_xz, forcing.velocity_xz)
        np.testing.assert_array_equal(f.ridge_thickness_m, forcing.ridge_thickness_m)
    np.testing.assert_array_equal(base.plate_id, blocks.plate_id)
    np.testing.assert_array_equal(plates.plate_id, both.plate_id)
    assert np.any(base.plate_id != plates.plate_id)
    assert base.crust_type.sum() == blocks.crust_type.sum()
    assert np.any(base.crust_type != blocks.crust_type)
    tags = labels["block_id"][blocks.crust_type == 1]
    assert tags.min() < -5 and tags.max() > 0
    for left, right in ((base, plates), (blocks, both)):
        for k in ("crust_type", "thickness_m", "deformation_age", "seed_province"):
            np.testing.assert_array_equal(getattr(left, k), getattr(right, k))
        # Only ocean age responds to the first planned opening.
        mask = left.crust_type == 1
        np.testing.assert_array_equal(left.age_steps[mask], right.age_steps[mask])
    for k in vars(both):
        np.testing.assert_array_equal(getattr(both, k), getattr(repeat, k))


def test_periodic_power_assignment_and_fragment_repair():
    g = Grid(57, 33)
    z, x = np.indices(g.shape)
    costs = [sum(v*v for v in g.displacement(x-a, z-b))
             for a in range(0, 57, 15) for b in (7, 22)]
    costs[2][0, 0] = -1.e6  # detached pixel on the corner
    a = weighted_partition(costs, 14)
    b = weighted_partition([g.translate(c, 22, 14) for c in costs], 14)
    np.testing.assert_array_equal(g.translate(a, 22, 14), b)
    assert a[0, 0] != 2


@pytest.mark.parametrize("grid", [Grid(64, 64), Grid(93, 45)])
def test_assembly_at_corner_matches_interior(grid):
    z, x = np.indices(grid.shape)
    rng = np.random.default_rng(5)
    reference = rng.normal(size=grid.shape)
    background = rng.normal(size=grid.shape)
    sites = [(1, 1, 14, 1.1, False), (grid.nx-1, grid.nz//2, 6, .3, True)]
    dx, dz = grid.nx//2, grid.nz//2
    original, shifted = {}, {}
    a = accrete(grid, 17, sites, x, z, background, reference, original)
    b = accrete(grid, 17, [(u+dx, v+dz, *rest) for u, v, *rest in sites],
                x, z, grid.translate(background, dx, dz), reference, shifted)
    np.testing.assert_array_equal(grid.translate(a, dx, dz), b)
    np.testing.assert_array_equal(grid.translate(original["block_id"], dx, dz), shifted["block_id"])


@pytest.mark.parametrize("grid", [Grid(81, 81), Grid(107, 63)])
def test_boundary_and_carrier_relocation(grid):
    cfg = Config(subduction=Subduction(), ocean_arcs=True)
    opts = Processes(underthrust=True, distributed_rift=True, core_offset=.65)
    old, drive = initialize(grid, 2026, cfg, processes=opts, blocks=True, weighted_plates=True)
    # Put a boundary across both cuts at the corner.
    p = old.plate_id
    z, x = np.argwhere((p != np.roll(p, 1, 0)) & (p != np.roll(p, 1, 1)))[0]

    def shift(a):
        return grid.translate(a, -x, -z)

    moved = replace(old, **{k: shift(a) for k, a in vars(old).items() if k != "step"})
    other = replace(drive, site_id=shift(drive.site_id),
                    ridge_thickness_m=shift(drive.ridge_thickness_m))
    rigid = replace(drive, velocity_xz=np.ones_like(drive.velocity_xz))
    translated, _ = advance(grid, old, rigid)
    np.testing.assert_array_equal(grid.translate(old.crust_id, 1, 1), translated.crust_id)
    for _ in range(4):
        t, u = {}, {}
        old, budget = advance(grid, old, drive, t)
        moved, shifted = advance(grid, moved, other, u)
        assert budget == pytest.approx(shifted, abs=1e-6, rel=1e-12)
        for k in ("boundary_type", "thickening_m", "loss_cause", "stretched", "breakup"):
            np.testing.assert_array_equal(shift(t[k]), u[k])
        for k, a in vars(old).items():
            if k != "step":
                np.testing.assert_array_equal(shift(a), getattr(moved, k))


def test_periodic_block_means_and_marine_passage():
    from geography_metrics import measure, reduce_period
    h = np.full((96, 160), -2000.)
    h[10:86, 30:130] = 300.
    h[26:70, 50:110] = -300.
    # An eight-cell strait to broad water crosses the cut after translation.
    h[44:52, :51] = -40.
    seed = np.zeros_like(h, bool)
    seed[2, 2] = True
    moved = np.roll(h, (-48, -40), (0, 1))
    for scale in (1, 4):
        row, _, (a, sea, width, depth) = measure(h, seed, scale)
        b = reduce_period(moved, scale)
        np.testing.assert_array_equal(b, np.roll(a, (-48//scale, -40//scale), (0, 1)))
        assert a.mean() == pytest.approx(h.mean())
        z, x = 48//scale, 80//scale
        assert sea[z, x] and width[z, x] <= 10 and depth[z, x] == 40.
        assert row["basins"] >= 1


def test_group_and_projection_across_cuts():
    from geography_metrics import extensions, islands
    land = np.zeros((160, 208), bool)
    land[30:110, 32:98] = True
    land[58:68, 98:151] = True
    for i in range(3):
        land[124:134, 116+i*22:126+i*22] = True
    for a in (land, np.roll(land, (31, 66), (0, 1))):
        stats, groups = islands(a, ~a, 1)
        assert stats["groups"] == 1 and stats["grouped"] == 3
        assert groups[0][0]["gap"] == 13.
        _, tips = extensions(a, 1)
        assert len(tips) == 1 and tips[0][0]["neck"] == 9.
