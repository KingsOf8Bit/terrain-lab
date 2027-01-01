"""Inheritance, erosion and wrap checks for continental buoyancy."""
from dataclasses import replace

import numpy as np
import pytest

from coarse_world import basement, fluvial, tectonics
from coarse_world.grid import Grid
from coarse_world.shortening import Processes


@pytest.mark.parametrize("grid", [Grid(96,96), Grid(128,80)])
@pytest.mark.parametrize("margins", [False,True])
@pytest.mark.parametrize("parameters", [basement.Parameters(),
    basement.Parameters(regional=True), basement.Parameters(regional=True, platform_m=220.)])
def test_rift_transports_and_retires_basement(grid, margins, parameters):
    w,f = tectonics.controlled_rift(grid)
    f = replace(f, processes=Processes(underthrust=True, distributed_rift=True))
    if margins:
        w = tectonics.with_margins(w)
    w = basement.initialize(grid, w, 355, parameters)
    assert np.any(w.basement_m)
    if parameters.platform_m>0:
        assert w.basement_m.min()==0

    def shift(a):
        return grid.translate(a, -19, 7)

    q = replace(w, **{k:shift(a) for k,a in vars(w).items() if k!="step"})
    moved = replace(f,site_id=shift(f.site_id),ridge_thickness_m=shift(f.ridge_thickness_m))
    stretched = opened = 0
    for _ in range(15):
        old, tr = w, {}
        w,_ = tectonics.advance(grid,old,f,tr)
        q,_ = tectonics.advance(grid,q,moved)
        keep = tr["loss_cause"]==0
        z,x = np.where(keep)
        dx,dz = f.velocity_xz[old.plate_id[keep]].T
        np.testing.assert_array_equal(w.basement_m[grid.index(x+dx,z+dz)],old.basement_m[keep])
        assert not w.basement_m[w.crust_type==0].any()
        assert w.basement_m.min()>=-320 and w.basement_m.max()<=950
        stretched += np.count_nonzero(w.basement_m[tr["stretched"]])
        opened += tr["breakup"].sum()
        for a,b in [(w.basement_m,q.basement_m),(w.elevation(),q.elevation())]:
            np.testing.assert_allclose(shift(a),b,atol=1e-8,rtol=0)
    assert stretched and opened


def test_platform_reworking_and_seed_replay():
    g = Grid(128,80)
    w,_ = tectonics.controlled_rift(g)
    p = basement.Parameters(regional=True, platform_m=220.)
    a = basement.initialize(g,w,355,p)
    b = basement.initialize(g,w,355,p)
    np.testing.assert_array_equal(a.basement_m,b.basement_m)
    original = a.basement_support()
    assert original.max()>100
    for key,field in (("extension",.25),("uplift_m",2000.)):
        changed = replace(a, **{key:np.full(g.shape,field)})
        np.testing.assert_allclose(changed.basement_support(),original/np.e,atol=1e-8)


def test_distinct_roots_thin_and_erode():
    g = Grid(96,64)
    w,f = tectonics.controlled_rift(g)
    w.thickness_m[w.crust_type==1] = 39_000.
    b = basement.initialize(g,w,9319)
    b.basement_m[:] = np.where(np.arange(g.nz)[:,None]<32,900.,-300.)*w.crust_type
    np.testing.assert_allclose(b.basement_support()[[16,48],0],[900.,-300.])
    thin = replace(b, thickness_m=.85*b.thickness_m)
    assert not thin.basement_support().any()
    f = replace(f, velocity_xz=np.ones((2,2),int), processes=Processes(underthrust=True))
    h = fluvial.History(g,0.,b.elevation(),fluvial.Parameters.suspended())
    for t in range(4):
        tr,old = {},b
        b,_ = tectonics.advance(g,old,f,tr)
        before = h.cut.copy()
        h.advance(old,b,f,tr,1)
        np.testing.assert_allclose(h.base,b.elevation())
        np.testing.assert_allclose(b.basement_support(),g.translate(old.basement_support(),1,1))
        assert (h.cut>=g.translate(before,1,1)).all()
        assert abs(h.rows[-1]["residual"])<1e-7
    assert h.cut.max()>0 and h.stock.max()>0
