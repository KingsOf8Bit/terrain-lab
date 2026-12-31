"""Tests for the passive diagnostics. No archived data required."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world.grid import Grid
from coarse_world.tectonics import controlled_rift, initialize, advance
from stock_basin import cut
from stock_budget import strip
from stock_replay import observe, tag_step
from stock_trace import window


@pytest.mark.parametrize("grid",[Grid(80,80),Grid(93,61)])
def test_tag_closure_and_shift(grid):
    w, f = initialize(grid, 2026)
    move = lambda field: grid.translate(field,19,-23)
    other = replace(w,**{k:move(a) for k,a in vars(w).items() if k!="step"})
    moved = replace(f,site_id=move(f.site_id),ridge_thickness_m=move(f.ridge_thickness_m))
    tags = w.thickness_m*w.crust_type*(1+1j*(w.crust_id%3==0))
    def step(w,f,tags):
        new,b,tr,stages = observe(grid,w,f)
        out,stats,_ = tag_step(grid,w,new,f.velocity_xz,tr,stages,tags)
        assert b["collision"] and b["continental_splits"] and b["numerical_fills"]
        np.testing.assert_allclose(stats["rejected"].real,b["cap_loss_m"],atol=1e-6)
        # No ancestry credit for copies. They can receive tagged shortening.
        clone = tr["repair"] & (new.crust_type==1)
        np.testing.assert_allclose(out.real[clone],tr["thickening_m"][clone],atol=1e-7)
        np.testing.assert_allclose(out.real[~clone],(new.thickness_m*new.crust_type)[~clone],atol=1e-6)
        return out
    np.testing.assert_allclose(move(step(w,f,tags)),step(other,moved,move(tags)),atol=1e-7)


@pytest.mark.parametrize("grid",[Grid(80,80),Grid(107,63)])
def test_breakup_is_a_vacancy(grid):
    old,f = controlled_rift(grid)
    for _ in range(10):
        trace = {}
        w,b = advance(grid,old,f,trace)
        if b["breakup_cells"]:
            mask = trace["breakup"]
            assert not w.crust_type[mask].any()
            assert not trace["arrivals"][mask].any()
            assert np.isin(old.crust_id[mask],w.crust_id[w.crust_type==1]).all()
            np.testing.assert_allclose((old.thickness_m*old.crust_type).sum(),
                                       (w.thickness_m*w.crust_type).sum(),rtol=1e-12)
            return
        old = w
    pytest.fail("expected rupture")


def test_shortening_can_lose_rock_with_unused_capacity():
    series = strip(Grid(320,12))
    assert series[8]["rejected"] < 1
    end = series[-1]
    assert end["capacity"] > end["rejected"] > 0
    assert end["loss"] > .5*end["incoming"]
    assert series[0]["continental"] - end["continental"] == 47*12


@pytest.mark.parametrize("shape",[(25,25),(23,31)])
def test_both_escape_routes_crossing_cuts(shape):
    wet = np.zeros(shape,bool)
    wet[0] = True
    left, right = np.zeros_like(wet), np.zeros_like(wet)
    left[0,0] = right[0,10] = True
    move = lambda a: np.roll(a,(-4,3),axis=(0,1))
    for expected in (2,1):
        assert cut(wet,left,right)[0] == cut(move(wet),move(left),move(right))[0] == expected
        wet[0,-1] = False
    np.testing.assert_array_equal(window(wet,(0,0),2),window(move(wet),(shape[0]-4,3),2))
