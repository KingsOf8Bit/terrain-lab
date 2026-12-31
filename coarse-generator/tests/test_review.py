from dataclasses import replace

import numpy as np
from PIL import Image
import pytest

from coarse_world import epochs
from coarse_world.grid import Grid
from coarse_world.render import clean_map
from coarse_world.resistance import coupled, respond
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, advance, controlled_rift, initialize
from review_cases import arc, collision, migration


@pytest.mark.parametrize("grid", [Grid(72,72),Grid(93,59)])
def test_response_shift(grid):
    opts = Processes(underthrust=True,distributed_rift=True,core_offset=.65,
                     varied_shapes=True,variable_capacity=True,mobile_axis=True)
    cfg = Config(subduction=Subduction(),ocean_arcs=True,reorganize=True)
    w,f = initialize(grid,137,cfg,processes=opts)
    def shift(a):
        return grid.translate(a,21,-15)
    q = replace(w,**{k:shift(a) for k,a in vars(w).items() if k!="step"})
    v = replace(f,site_id=shift(f.site_id),ridge_thickness_m=shift(f.ridge_thickness_m))
    for _ in range(12):
        old,other = w,q
        a,b = respond(grid,w,f,.06), respond(grid,q,v,.06)
        np.testing.assert_array_equal(a.velocity_xz,b.velocity_xz)
        w,_ = advance(grid,w,a)
        q,_ = advance(grid,q,b)
        f = epochs.reorganize(grid,old,w,f,137,[],24,realized=a.velocity_xz,sustained=True)
        v = epochs.reorganize(grid,other,q,v,137,[],24,realized=b.velocity_xz,sustained=True)
        for k in vars(w):
            if k!="step":
                np.testing.assert_array_equal(shift(getattr(w,k)),getattr(q,k))


def test_contact_response_is_selective():
    g = Grid(160,48)
    w,f = controlled_rift(g)
    np.testing.assert_array_equal(coupled(g,w,f,.06),f.velocity_xz)
    closing = replace(f,velocity_xz=-f.velocity_xz)
    initial = coupled(g,w,closing,.06)[0,0]
    w.uplift_m.fill(2800)
    assert 0 < coupled(g,w,closing,.06)[0,0] < initial < 1


def test_collision_reopening():
    records = collision(None,"A")
    assert not records[0]["rock_bridge"] and records[0]["gap_ids"]>0
    for r in records[16:53]:
        assert r["dry_bridge"] and r["rock_bridge"] and r["owners"]==2 and not r["gap_ids"]
    assert all(not r["dry_bridge"] and not r["rock_bridge"] for r in records[-8:])
    assert any(r["breakup"] for r in records[53:])
    end = records[-1]
    assert min(end["on_host"],end["host_on_other"],end["inherited_gain"])>0
    control = collision(None,"A",unload=True)
    def first(rows):
        return next(r["t"] for r in rows if r["breakup"])
    assert first(records)>first(control)


@pytest.mark.parametrize("shift,retain",[(False,False),(True,False),(False,True),(True,True)])
def test_host_relative(shift,retain):
    rows = migration(None,shift,retain)
    def line(t):
        return [r for r in rows if r["t"]==t]
    def peak(t):
        return max(line(t),key=lambda r:r["active"])
    old,young = peak(6),peak(34)
    j = old["inland"]
    assert (young["inland"]-j>=12)==shift
    assert (line(34)[j]["active"]<.25*old["active"])==shift
    after = line(48)[j]
    assert after["id"] == old["id"] and after["active"]==0
    assert (after["gain"]>=2200 and after["elevation"]-line(0)[j]["elevation"]>=300)==retain


def test_fragment_and_arc():
    rows = collision(None,"C")
    initial = rows[0]["incoming_upper"]
    assert not rows[0]["rock_bridge"]
    assert all(r["rock_bridge"] and r["dry_bridge"] and r["on_host"]>.5*initial and
               r["upper_on_host"]>.1*initial for r in rows[40:])
    on,off = arc()[11:13]
    assert on["max_arc"]>0 and off["max_arc"]==0
    assert off["thickness"]==on["thickness"] and not off["continental"]


def test_png_cut(tmp_path):
    e = np.arange(33,dtype=float).reshape(3,11)-15
    clean_map(e,0,tmp_path/"a.png")
    clean_map(e,0,tmp_path/"b.png",cut_x=10,cut_z=2)
    with Image.open(tmp_path/"a.png") as a, Image.open(tmp_path/"b.png") as b:
        assert a.size==(11,3) and a.mode=="RGB"
        np.testing.assert_array_equal(np.roll(np.asarray(a),(-2,-10),axis=(0,1)),np.asarray(b))
