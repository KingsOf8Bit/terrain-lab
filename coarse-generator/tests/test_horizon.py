from dataclasses import replace

import numpy as np
import pytest

from coarse_world.grid import Grid
from coarse_world.refinement import fractional_step
from coarse_world.tectonics import controlled_arc
from coarse_world.water import calibrate, marine_mask, ocean_draw
from horizon_basins import connections


@pytest.mark.parametrize("grid", [Grid(72,72), Grid(93,51)])
@pytest.mark.parametrize("dt", [1,.5,.25])
def test_fractional_corner_seam_and_clock(grid,dt):
    w,f=controlled_arc(grid)
    v=np.array([[.75,.5],[.75,.5]])
    r=np.zeros_like(v)
    initial=w
    for i in range(int(8/dt)):
        w,b,r=fractional_step(grid,w,f,v,dt,r)
        assert not b["removed"] and not b["created"]
        assert (abs(r)<1).all()
    np.testing.assert_array_equal(w.crust_id,grid.translate(initial.crust_id,6,4))
    np.testing.assert_array_equal(w.age_steps,grid.translate(initial.age_steps,6,4)+8)
    assert w.crust_id[3,5]==initial.crust_id[-1,-1]


@pytest.mark.parametrize("grid", [Grid(72,72),Grid(100,59)])
@pytest.mark.parametrize("dt", [1,.5,.25])
def test_fractional_consumption_and_face_activity(grid,dt):
    w,f=controlled_arc(grid)
    v=.75*f.velocity_xz
    def shift(a):
        return grid.translate(a,23,-13)
    other=replace(w,**{k:shift(a) for k,a in vars(w).items() if k!="step"})
    moved=replace(f,site_id=shift(f.site_id),ridge_thickness_m=shift(f.ridge_thickness_m))
    r=q=np.zeros_like(v)
    consumed=0
    for _ in range(int(8/dt)):
        a,c={},{}
        w,b,r=fractional_step(grid,w,f,v,dt,r,a)
        other,d,q=fractional_step(grid,other,moved,v,dt,q,c)
        consumed+=b["subducted"]
        assert b==pytest.approx(d,rel=1e-12,abs=1e-7)
        assert b["removed"]==b["subducted"]==b["ocean_births"]
        assert np.all(w.trench_m[:, -3]==-1600)
        assert w.arc_m.max()>0
        for key,field in vars(w).items():
            if key!="step":
                np.testing.assert_array_equal(shift(field),getattr(other,key))
        for k in a:
            np.testing.assert_array_equal(shift(a[k]),c[k])
    assert consumed==6*grid.nz


def test_subcell_shear_repair_and_inactive_contact():
    g=Grid(88,54)
    w,f=controlled_arc(g)
    z,x=np.indices(g.shape)
    w.plate_id[:]=(x-(z%4<2))%g.nx<g.nx//2
    v=np.array([[0,.75],[0,-.75]])
    r=np.zeros_like(v)
    cleanup=0
    for _ in range(16):
        w,b,r=fractional_step(g,w,f,v,.25,r)
        assert b["subducted"]==b["collision"]==0
        assert not w.trench_m.any() and not w.arc_m.any()
        cleanup+=b["numerical_removals"]
    assert cleanup>0


def test_calibration_wrap_and_inland_water():
    e=np.arange(60*96,dtype=float).reshape(60,96)
    e[5:10,8:12]=-5
    e[4:11,7]=e[4:11,12]=9000
    e[[4,10],7:13]=9000
    d=calibrate(e,.7)
    sea=marine_mask(e,d)
    assert abs(sea.mean()-.7)<=1/e.size
    assert not sea[6,10] and e[6,10]<=d
    move=lambda a: np.roll(a,(-6,-9),(0,1))
    assert calibrate(move(e),.7)==d
    np.testing.assert_array_equal(move(sea),marine_mask(move(e),d))
    assert ocean_draw(137)==ocean_draw(137)
    assert .6<=ocean_draw(42)<=.8
    with pytest.raises(ValueError):
        ocean_draw(42,[.9,.5,.7])


def test_two_openings_reach_broad_water_across_cut():
    water=np.zeros((40,60),bool)
    water[10:25,:15]=True
    water[10:25,-8:]=True
    water[12:14,:34]=True
    water[21:23,:34]=True
    pocket=water.copy()
    pocket[:,15:-8]=False
    source=np.zeros_like(water)
    source[:,30]=True
    centre=np.zeros_like(water)
    centre[18,0]=True
    _,paths=connections(water,pocket,source,centre,water.astype(float))
    assert len(paths)==2
    for item in paths:
        cells=item["flat_indices"]
        assert source.ravel()[cells[-1]] and centre.ravel()[cells[0]]
        assert water.ravel()[cells].all()


def test_ocean_target_uses_initial_marine_area_without_changing_motion(tmp_path):
    import json
    from coarse_world import main
    from coarse_world.tectonics import Config, simulate

    grid=Grid(84,58)
    main(["--case","tectonics","--seed","137","--nx","84","--nz","58","--steps","8",
          "--epochs","--ocean-target","--out",str(tmp_path)])
    frames, _, _=simulate(grid,137,8,Config(reorganize=True))
    meta=json.loads((tmp_path/"metadata.json").read_text())
    assert meta["ocean_target"]["initial_target"]==ocean_draw(137)
    assert meta["sea_level_m"]==calibrate(frames["start"].elevation(),ocean_draw(137))
    for stage,world in frames.items():
        with np.load(tmp_path/f"{stage}.npz") as data:
            for key,a in vars(world).items():
                if key!="step":
                    np.testing.assert_array_equal(a,data[key])
            np.testing.assert_array_equal(data["depth_m"],np.maximum(meta["sea_level_m"]-world.elevation(),0))
