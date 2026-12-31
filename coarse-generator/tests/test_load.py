from dataclasses import replace

import numpy as np
import pytest

from coarse_world.grid import Grid
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coarse_world.tectonics import Config, advance, initialize, controlled_rift, layered
from load_fixture import strip


def test_shortening_storage_with_identical_swept_area():
    before = strip(True,False)[-1]
    after = strip(True,True)[-1]
    assert before["loss"]>2e7 and after["loss"]==0
    assert 0 < after["lower"] < before["loss"]
    assert after["cells"]==before["cells"]
    assert after["max_h"]<=58900.0001


def test_localized_and_distributed():
    for changed, rupture in ((False,4),(True,7)):
        stopped = strip(False,changed,stop=2)
        sustained = strip(False,changed)
        assert (stopped[-1]["wet_width"]==0)==changed
        assert not sum(r["breakups"] for r in stopped)
        assert next(r["t"] for r in sustained if r["breakups"])==rupture
        assert sustained[-1]["wet_width"]>0


@pytest.mark.parametrize("grid",[Grid(81,81),Grid(107,63)])
def test_layers_conserve_after_cut_shift(grid):
    opts = Processes(underthrust=True, distributed_rift=True, tapered_rift=True, evolving_supply=True)
    w,f = initialize(grid,137,Config(subduction=Subduction(),ocean_arcs=True),processes=opts)
    move = lambda a: grid.translate(a,33,-17)
    q = replace(w,**{k:move(a) for k,a in vars(w).items() if k!="step"})
    v = replace(f,site_id=move(f.site_id),ridge_thickness_m=move(f.ridge_thickness_m))
    initial = w.original_m.sum()
    total = w.thickness_m.sum()
    copies = 0
    for _ in range(12):
        tr = {}
        w,b = advance(grid,w,f,tr)
        q,c = advance(grid,q,v)
        for k in vars(w):
            if k!="step":
                np.testing.assert_array_equal(move(getattr(w,k)),getattr(q,k))
        initial -= b["original_deleted_m"]
        copies += b["repair_thickness_m"]
        assert abs((w.original_m+w.buried_original_m).sum()-initial)<1e-4
        assert (w.original_m<=w.thickness_m+1e-7).all()
        assert (w.buried_original_m<=w.buried_m+1e-7).all()
        assert not w.buried_m[w.crust_type==0].any()
        assert abs(b["storage_residual_m"])<1e-4
        total += (b["created_thickness_m"]-b["subducted_thickness_m"]-b["unsupported_thickness_m"]
                  -b["numerical_removals_thickness_m"]-b["lower_deleted_m"])
        assert abs(w.thickness_m.sum()+w.buried_m.sum()-total)<1e-4
        assert c["subducted"]==b["subducted"]
    assert copies and w.buried_m.any() and initial>0


def test_lower_layer_survives_split_and_movement():
    g = Grid(112,63)
    w,f = controlled_rift(g)
    w = layered(w)
    w.buried_original_m[0,0] = w.buried_m[0,0] = 10000
    stock = w.original_m.sum()+10000
    f = replace(f,processes=Processes(underthrust=True))
    for _ in range(5):
        w,b = advance(g,w,f)
        assert abs(w.original_m.sum()+w.buried_original_m.sum()-stock)<.001
    assert w.new_ocean.any()
    assert 0 < w.buried_m.sum() < 10000
    with pytest.raises(ValueError,match="drop"):
        advance(g,w,replace(f,processes=Processes()))


def test_birth_supply_on_translating_diagonal():
    from coarse_world.extension import fill_openings

    grid = Grid(93,67)
    for change in (False,True):
        w,f = initialize(grid,61,processes=Processes(evolving_supply=change))
        f = replace(f,extension=False)
        values = []
        for t in (1,2,3):
            pos = (-t % grid.nz,t)
            gap = np.zeros(grid.shape,bool)
            gap[pos] = True
            dest = replace(w,step=t,**{k:a.copy() for k,a in vars(w).items() if k!="step"})
            fill_openings(grid,w,dest,f,gap)
            values.append(dest.thickness_m[pos])
            assert dest.age_steps[pos]==0
        assert len(set(values))==(3 if change else 1)


def test_wrapped_thinning_edge():
    grid = Grid(144,48)
    for change in (False,True):
        w,f = controlled_rift(grid)
        w.thickness_m[w.crust_type==1] = 38000.
        q,b = advance(grid,w,replace(f,processes=Processes(tapered_rift=change)))
        peak = np.abs(np.diff(q.thickness_m[0,:12])).max()
        assert np.isclose(peak,2761.12854 if change else 4750.)
        assert abs(q.thickness_m[q.crust_type==1].sum()-w.thickness_m[w.crust_type==1].sum())<1e-5
        assert b["continental_splits"]==grid.nz*2
