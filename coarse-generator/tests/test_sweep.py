from dataclasses import replace

import numpy as np
import pytest

from coarse_world.grid import Grid
from coarse_world.refinement import fractional_step
from coarse_world.tectonics import controlled_arc
from sweep_fixture import run


@pytest.mark.parametrize("dt", [1, .5, .25])
def test_swept_debit(dt):
    stats, _, ids, _ = run(dt, (.4375,0.))
    assert stats["ocean0_m"] == 96*15*7000
    assert not stats["numerical_removals"] and not stats["numerical_fills"]
    assert set(ids) == set(np.arange(128*96).reshape(96,128)[:,-15:].ravel())


@pytest.mark.parametrize("grid", [Grid(80,80),Grid(80,160)])
def test_oblique_corner_shift(grid):
    w,f = controlled_arc(grid)
    z,x = np.indices(grid.shape)
    w.plate_id[:] = (2*x+z)%grid.nx < grid.nx//2
    w.age_steps[:] = np.where(w.plate_id,70,130)
    # Variable thickness tests material selection independently of the count.
    w.thickness_m[:] += x+z
    move = lambda a: grid.translate(a,23,-19)
    q = replace(w,**{k:move(a) for k,a in vars(w).items() if k!="step"})
    g = replace(f,site_id=move(f.site_id),ridge_thickness_m=move(f.ridge_thickness_m))
    v = np.array([[.75,-.5],[.4375,-.5]])
    r = s = np.zeros_like(v)
    expected = w.thickness_m[(2*x+z)%grid.nx >= grid.nx-10].sum()
    total = 0
    for _ in range(32):
        a,c = {},{}
        w,b,r = fractional_step(grid,w,f,v,.5,r,a)
        q,d,s = fractional_step(grid,q,g,v,.5,s,c)
        total += b["subducted_thickness_m"]
        assert b == d
        for k,field in vars(w).items():
            if k!="step":
                np.testing.assert_array_equal(move(field),getattr(q,k))
        for k,field in a.items():
            np.testing.assert_array_equal(move(field),c[k])
    assert total == expected


def test_decimal_frame_and_mixed_polarity():
    grid = Grid(82,47)
    w,f = controlled_arc(grid)
    w.crust_type[w.plate_id==1] = 1
    w.thickness_m[w.plate_id==1] = 38000
    v = np.array([[.4125,.2],[.1,.2]])
    rem = np.zeros_like(v)
    total = 0
    for _ in range(192):
        w,b,rem = fractional_step(grid,w,f,v,.25,rem)
        total += b["subducted_thickness_m"]
        assert b["unfulfilled_columns"] == b["numerical_removals"] == b["ocean_ocean"] == 0
    assert total == 47*15*7000
    assert w.belt_m.max()>0 and not w.arc_m.any()


def test_shear_has_no_debit_or_uplift():
    stats, _, _, w = run(.25,(.4375,-.375),"shear",duration=8)
    assert stats["subducted"]==stats["collision"]==stats["uplift_m"]==0
    assert not w.trench_m.any() and not w.arc_m.any()


@pytest.mark.parametrize("dt",[1.,.5,.25])
def test_common_drift_after_undoing_frame(dt):
    fixed,_,ids,a = run(dt,(0.,0.),"oblique",duration=16)
    moving,_,others,b = run(dt,(.4375,-.375),"oblique",duration=16)
    assert fixed["ocean0_m"] == moving["ocean0_m"] == 192*5*7000
    assert sorted(ids)==sorted(others)
    for k in ("plate_id","age_steps","thickness_m","crust_type","trench_m"):
        np.testing.assert_array_equal(getattr(a,k),np.roll(getattr(b,k),(6,-7),axis=(0,1)))


def test_junction_cannot_spend_one_column_twice():
    from coarse_world.tectonics import advance

    g=Grid(72,40)
    w,f=controlled_arc(g)
    _,x=np.indices(g.shape)
    w.plate_id[:] = np.where(x<36,0,np.where(x==36,1,2))
    f=replace(f,velocity_xz=np.array([[1,0],[0,0],[-1,0]]),
              arcs=replace(f.arcs,mean_age=np.array([130,70,60])))
    trace={}
    _,b=advance(g,w,f,trace)
    assert (trace["arrivals"][:,36]==3).all()
    assert b["subducted"]==0
    assert 0 < b["unfulfilled_columns"] == b["swept_columns"] <= 2*g.nz
    assert b["unfulfilled_m"]==7000*b["unfulfilled_columns"]
