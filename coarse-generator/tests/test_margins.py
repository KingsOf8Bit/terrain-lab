"""Material, motion, datum and periodicity checks for the opt-in response."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world import margins, tectonics as te
from coarse_world.boundaries import REPAIR
from coarse_world.grid import Grid
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from margin_fixture import section, sequence


def test_departed_ridge_and_cooling():
    g = Grid(384,48)
    levels = {}
    for a,w,events in sequence(g,72):
        t = w.step
        sample = (12,t)
        assert w.crust_id[sample]==12*g.nx
        if t<7:
            assert not w.margin_heat.any()
        else:
            assert w.last_rupture[sample]==7
            assert w.age_steps[sample]==250+t
            assert w.age_steps[12,t-7]==t-7
            assert w.age_steps[12,0]==0
            if t>7:
                assert events["spreading_births"]==2*g.nz
            if t in (24,72):
                levels[t] = w.elevation()[sample]
                assert w.margin_support()[12,0]==0
                assert not w.margin_heat[w.crust_type==0].any()
                assert w.elevation()[sample]>a.elevation()[sample]+200
    assert levels[24]>levels[72]+200


def test_failed_extension_and_unrelated_coast():
    g = Grid(256,32)
    for a,w,b in sequence(g,24,failed_steps=2):
        assert not w.margin_heat.any()
        np.testing.assert_array_equal(a.elevation(),w.elevation())
    assert w.rift_heat.max()>.05
    assert not w.new_ocean.any()
    # Unrelated coast on the far side of the opposite opening.
    for a,w,b in sequence(g,24):
        pass
    far = slice(84,110)
    assert w.expressed_heat.max()>0
    np.testing.assert_array_equal(a.elevation()[:,far],w.elevation()[:,far])


@pytest.mark.parametrize("g",[Grid(72,72),Grid(104,63)])
def test_margin_translation_across_both_cuts(g):
    cfg = te.Config(subduction=Subduction(),ocean_arcs=True)
    opts = Processes(underthrust=True,distributed_rift=True,core_offset=.65)
    a,f = te.initialize(g,61,cfg,processes=opts)
    w = te.with_margins(a)
    f = replace(f,passive_only=True)
    def move(field):
        return g.translate(field,19,-13)
    q = replace(w,**{key:move(value) for key,value in vars(w).items() if key!="step"})
    other = replace(f,site_id=move(f.site_id),ridge_thickness_m=move(f.ridge_thickness_m))
    heated = False
    for _ in range(15):
        a,b = te.advance(g,a,f)
        w,c = te.advance(g,w,f)
        q,_ = te.advance(g,q,other)
        assert b==c
        for key,value in vars(w).items():
            if key!="step":
                np.testing.assert_array_equal(move(value),getattr(q,key))
        np.testing.assert_array_equal(move(w.elevation()),q.elevation())
        assert (w.expressed_heat<=w.margin_heat+1e-10).all()
        assert (w.margin_heat<=w.rift_heat+1e-10).all()
        assert not w.rift_heat[(w.birth_source==REPAIR)|(w.crust_type==0)].any()
        heated |= w.expressed_heat.any()
    assert heated


def test_reworking_and_reopening_do_not_stack_heat():
    g = Grid(128,24)
    w = te.with_margins(te.controlled_rift(g)[0])
    w.rift_heat[w.crust_type==1]=.5
    event = np.zeros(g.shape,bool)
    event[:,0]=True
    w.crust_type[event]=0
    w.rift_heat[event]=0
    idle = np.zeros(g.shape)
    margins.finish_step(w,event,idle,1)
    initial = w.margin_heat.copy()
    margins.finish_step(w,event,idle,1)
    assert w.margin_heat.max()<initial.max()
    margins.finish_step(w,event&False,idle,1,fraction=0.)
    assert not w.margin_support().any()
    assert w.margin_heat.max()>0
    margins.finish_step(w,event&False,idle,1)
    assert w.margin_support().max()>0


def test_first_crossing_truncates_bays():
    x = np.arange(5)
    heights = np.array([100.,-100.,-400.,100.,-3000.])
    result = section(x,heights)
    assert result["shelf"]==1
    assert np.isnan(result["deep"])
    assert section(x,-np.abs(heights)) is None
