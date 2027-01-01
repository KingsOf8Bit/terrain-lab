"""M22 material histories and fixed-extent controls."""
from dataclasses import replace
import json
from types import SimpleNamespace

import numpy as np
import pytest

from coarse_world import fluvial, resolution, tectonics as te
from coarse_world.fronts import configure
from coarse_world.grid import Grid
from coarse_world.provinces import bank_spread, mantle
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from province_cases import history


@pytest.mark.parametrize("grid", [Grid(72,72), Grid(96,56)])
def test_provinces_cross_both_cuts(grid):
    cfg = te.Config(ocean_arcs=True, subduction=Subduction())
    w, f = te.initialize(grid, 2026, cfg, processes=Processes(underthrust=True,core_offset=.65))
    a = configure(grid, f.arcs, 2026, False, .16, True)
    f = replace(f, arcs=replace(a, mainland=True, bank_spread=True))
    def move(a):
        return grid.translate(a,-19,24)
    u = replace(w, **{k:move(a) for k,a in vars(w).items() if k!="step"})
    g = replace(f, site_id=move(f.site_id), ridge_thickness_m=move(f.ridge_thickness_m))
    p = replace(fluvial.Parameters.suspended(), folds=True, subsidence=True, platform_trap=True)
    h,j = [fluvial.History(grid,0.,s.elevation(),p,arc_build_time=6.) for s in (w,u)]
    for step in range(6):
        old, other, tr, qr = w,u,{},{}
        w,_ = te.advance(grid,w,f,tr)
        u,_ = te.advance(grid,u,g,qr)
        h.advance(old,w,f,tr,1)
        j.advance(other,u,g,qr,1)
        for key,layer in h.fields().items():
            np.testing.assert_allclose(move(layer),j.fields()[key],atol=1e-8,rtol=0,err_msg=key)
        cont = w.crust_type == 1
        assert not w.arc_m[cont & (w.belt_m==0)].any()
        assert not h.fields()["subsidence_m"][~cont].any()
        assert abs(h.rows[-1]["residual"]) < 1e-6
        np.testing.assert_allclose(h.height, w.elevation(include_arc=False)+h.volcanism.gross
                                   - h.fields()["subsidence_m"]-h.cut+h.stock,atol=1e-8)
    assert h.fields()["fold_step"].any() and h.fields()["subsidence_m"].max()>0
    assert sum(r["continental_input"] for r in h.volcanism.rows)>0
    for key in ("plateau","hotspot"):
        np.testing.assert_array_equal(move(mantle(grid,f.site_id,15,**{key:True})),
                                      mantle(grid,g.site_id,15,**{key:True}))
        assert not mantle(grid,f.site_id,49,**{key:True}).any()


def test_bank_flux_only_crosses_ocean_faces():
    grid = Grid(32,24)
    w,_ = te.controlled_arc(grid)
    w.crust_type[1,0] = 1
    target = np.zeros(grid.shape)
    target[0,0] = 5000
    a = bank_spread(target,w)
    assert 0 < a[0,0] < 5000 and a.sum()==5000
    assert a[-1,0]>0 and a[0,1]>0 and a[0,-1]==a[1,0]==0


def test_mainland_shutdown_same_carrier():
    for g,w,f,h,tr,b in history("mainland"):
        v = h.volcanism
        if w.step==28:
            site = np.unravel_index(v.stock.argmax(),g.shape)
            assert w.belt_m[site]>0 and w.crust_type[site]
            idx, built, stock = w.crust_id[site], v.gross.copy(),v.stock[site]
        if w.step>28:
            assert w.crust_id[site]==idx and not w.arc_m.any()
            np.testing.assert_array_equal(v.gross,built)
            assert not v.added.any() and not w.belt_m.any()
    assert 300<v.stock[site]<stock
    assert v.last[site]<=28


def test_local_opening_no_eruptions():
    for g,w,f,h,tr,b in history("backarc"):
        assert not h.volcanism.stock.any()
        if w.step==16:
            assert tr["opening"][:,150:167].any()
            assert tr["stretched"].any() and w.belt_m.max()>0
    assert h.height[64,162]<-2000
    assert min(h.height[64,128],h.height[64,184])>400


def test_fixed_extent_and_motion(tmp_path):
    parent,grid,s = resolution.grids(768,384,True)
    assert parent.shape==(256,512) and grid.cell_blocks*grid.nx==1_335_840
    assert grid.cell_blocks*grid.nz==667_920
    assert resolution.grids(768,384,False)[1].cell_blocks == parent.cell_blocks
    with pytest.raises(ValueError):
        resolution.grids(768,385,True)
    path = tmp_path/"history.json"
    args = SimpleNamespace(seed=42,steps=4,motion_history=path)
    v = np.array([[1,-1],[-1,0]])
    data = dict(args=dict(seed=42,nx=512,nz=256),pitch=parent.cell_blocks,events=[],
                states=[dict(velocity_xz=v.tolist())]*5)
    path.write_text(json.dumps(data))
    command, motion = resolution.schedule(args,parent,s)
    np.testing.assert_array_equal(command[0],v)
    np.testing.assert_array_equal(motion[:4].sum(0),6*v)
    data["events"] = [dict(kind="split")]
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        resolution.schedule(args,parent,s)


def test_rounded_comotion_is_not_convergence(tmp_path):
    # Two plates start out of phase. Equal velocities can release unequal
    # integer strips on the next interval. Both sides stay numerical.
    path = tmp_path/"history.json"
    parent,g,scale = resolution.grids(768,96,True)
    args = SimpleNamespace(seed=42,steps=1,motion_history=path)
    rows = [dict(velocity_xz=v) for v in ([[1,0],[0,0]],[[1,0],[1,0]])]
    path.write_text(json.dumps(dict(args=dict(seed=42,nx=512,nz=64),pitch=parent.cell_blocks,
                                    events=[],states=rows)))
    command,shifts = resolution.schedule(args,parent,scale)
    w,f = te.controlled_arc(g)
    v = replace(f,velocity_xz=shifts[1],command_xz=command[1])
    new,b = te.advance(g,w,v)
    assert b["gaps"]==b["numerical_fills"]==b["numerical_removals"]==g.nz
    assert not b["subducted"] and not b["collision"] and not new.arc_m.any()


def test_refine_sample_identity_and_wrapped_forcing():
    parent,g,s = resolution.grids(768,96,True)
    w,f = te.controlled_arc(parent)
    labels = {"tag":w.crust_type.copy()}
    refined,drive = resolution.refine(g,s,w,f,labels,None)
    assert refined.plate_id.shape==g.shape
    np.testing.assert_array_equal(refined.crust_id,drive.site_id)
    assert np.unique(refined.crust_id).size==g.nx*g.nz
    assert drive.arcs.offset==15 and drive.sampling_scale==s
    signal = np.zeros(parent.shape)
    signal[0,0] = 1
    assert resolution.sample(signal,s,1)[-1,-1]>0


def test_mantle_history_after_shutdown():
    for name,end in (("hotspot",48),("plateau",24)):
        for g,w,f,h,tr,b in history(name):
            v = h.volcanism
            if w.step==end:
                gross = v.gross.copy()
            if w.step>end:
                assert not v.added.any()
                np.testing.assert_array_equal(v.gross,g.translate(gross,w.step-end,0))
        assert v.rows[-1]["remaining"]>0
        if name=="hotspot":
            assert np.all(np.diff(v.last[48,96:129])<0)
            assert h.height[48,96:129].min()>0
        else:
            assert (h.height>0).sum()>800
            assert np.ptp(h.height[44:52,110:120])<50


@pytest.mark.parametrize("name", ["trap","graded"])
def test_local_shelf_capture_and_sources(name):
    from province_load import sources
    details = {}
    for g,w,f,h,tr,b in history(name,details):
        if not w.step:
            continue
        tag = sources(g,details["graph"],details,h.p.plume_steps)
        assert tag.sum()==pytest.approx(h.rows[-1]["platform_capture"],abs=1e-7)
        assert h.rows[-1]["offshore"]>=-1e-7
        if w.step==24:
            assert tag.sum()>0
            break
