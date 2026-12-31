"""Controlled histories. No fixture forcing is used in generated worlds."""
from dataclasses import asdict, replace
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from coarse_world import tectonics as te
from coarse_world.arcs import arc_forcing
from coarse_world.connectivity import wrapped_labels
from stock_replay import observe, tag_step
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction


def initial(case, storage):
    g = Grid(320, 48)
    z, x = np.indices(g.shape)
    r = x - 160
    host = (r >= (0 if case == "B" else 8)) & (r < 104)
    incoming = (r < -8) & (r >= -104)
    if case == "C":
        incoming &= (r >= -22) & (abs(z-24) < 11)
    if case == "B":
        incoming[:] = False
    land = host | incoming
    ids = z*g.nx+x
    w = te.World(0, (r >= 0).astype(np.int16), ids, np.where(land, 240, 120),
                 land.astype(np.uint8), np.where(land, 38000., 7000.),
                 np.zeros(g.shape), land.astype(np.uint8), np.full(g.shape,-1), np.zeros(g.shape))
    f = te.Forcing(np.array([[1,0],[0,0]]), np.full(g.shape,7000.), ids,
                   subduction=Subduction(), arcs=arc_forcing(g,w,2,42),
                   processes=Processes(underthrust=storage))
    tag = incoming * w.thickness_m
    if storage:
        w = replace(te.layered(w), original_m=tag)
    return g,w,f,tag


def connection(mask, left, right):
    groups = wrapped_labels(mask)
    return bool(np.intersect1d(groups[mask & left], groups[mask & right]).size)


def collision(folder, case, storage=False, unload=False):
    g,w,f,tag = initial(case, storage)
    incoming = tag.sum()
    host = (w.thickness_m*w.crust_type).sum()-incoming
    rejected = numeric = rejected_all = 0.
    removed_tag = removed_host = 0.
    rows = []
    buried = np.zeros_like(tag)
    for t in range(85):
        vx = 1 if t<=40 else (-1 if case=="A" and t>52 else 0)
        drift = int(case=="C" and t>40)
        motion = replace(f, velocity_xz=np.array([[vx,drift],[0,drift]]))
        b = {}
        if t:
            old,tr = w,{}
            if storage:
                w,b = te.advance(g,old,motion,tr)
                tag,buried = w.original_m,w.buried_original_m
            else:
                w,b,tr,stages = observe(g,old,motion)
                tag,stats,_ = tag_step(g,old,w,motion.velocity_xz,tr,stages,tag)
                rejected += stats["rejected"]
                numeric += stats["numeric"]
            assert b["numerical_fills"] == b["numerical_removals"] == 0
            rejected_all += b["cap_loss_m"]
        rock = w.crust_type==1
        total = w.thickness_m*rock
        lower = getattr(w,"buried_m",np.zeros_like(tag))
        dry = w.elevation()>0
        right = w.plate_id==1
        stock = tag+buried
        other = total+lower-stock
        assert np.min(other)>-.001 and np.min(stock)>-.001
        residual = stock.sum()+rejected+numeric+removed_tag-incoming
        host_error = other.sum()+rejected_all-rejected+removed_host-host
        assert max(abs(residual),abs(host_error)) < .001
        orig = w.crust_id < rock.size
        x0 = w.crust_id % g.nx
        left_id = orig & rock & (x0<160)
        right_id = orig & rock & (x0>=160)
        if t==52:
            seam = (w.uplift_m>700)
            marked = np.zeros((t+1)*rock.size,bool)
            marked[w.crust_id[seam]] = True
        inherited = (marked[np.minimum(w.crust_id,marked.size-1)] & (w.crust_id<marked.size)
                     if t>=52 else np.zeros_like(rock))
        rows.append(dict(t=t,vx=vx,drift_z=drift,owners=len(np.unique(w.plate_id)),
                         gap_ids=(orig & (x0>=152)&(x0<168)).sum(),
                         dry_bridge=connection(dry,left_id,right_id),
                         rock_bridge=connection(rock,left_id,right_id),
                         original_incoming=left_id.sum(),incoming_upper=tag.sum(),incoming_lower=buried.sum(),
                         on_host=stock[right].sum(),upper_on_host=tag[right].sum(),
                         on_original_host=stock[right_id].sum(),host_on_other=other[~right].sum(),
                         host_stock=other.sum(),host_cap=rejected_all-rejected,incoming_cap=rejected,
                         control_tag=removed_tag,control_host=removed_host,numerical=numeric,residual=residual,host_residual=host_error,
                         inherited=inherited.sum(),inherited_dry=(inherited&dry).sum(),
                         inherited_gain=w.uplift_m[inherited].sum(),inherited_strain=w.extension[inherited].sum(),
                         incoming_dry=stock[dry].sum(),retained_gain=w.uplift_m.sum(),
                         ocean_sink=b.get("subducted_thickness_m",0),breakup=b.get("breakup_cells",0),
                         splits=b.get("continental_splits",0),collision=b.get("collision",0)))
        if folder and t in (0,16,24,40,52,56,64,84):
            np.savez_compressed(folder/f"t{t}.npz",**vars(w),incoming=tag,deep=buried,elevation_m=w.elevation())
        if unload and t==52:
            # Separate counterfactual. Subtract only the retained gain,
            # debiting both tags proportionately, leave contact unchanged.
            gain = w.uplift_m/.14
            debit = tag*gain/w.thickness_m
            removed_tag = debit.sum()
            removed_host = gain.sum()-removed_tag
            tag = tag-debit
            w = replace(w, thickness_m=w.thickness_m-gain, uplift_m=np.zeros_like(gain))
    return rows


def migration(folder, migrate=False, retain=False):
    g,w,f,_ = initial("B", False)
    # Both plates translate north. Only relative x sweep contributes.
    rows = []
    flux = 0.
    for t in range(49):
        deposited = 0.
        if t:
            velocity = np.array([[int(t<=36),-1],[0,-1]])
            offset = 10 + (.75*flux if migrate else 0.)
            motion = replace(f, velocity_xz=velocity, subduction=Subduction(belt_offset=offset))
            old,tr = w,{}
            w,b = te.advance(g,old,motion,tr)
            debit = b["subducted_thickness_m"]
            flux += b["subducted"]/g.nz
            if retain and debit:
                # Fixture-only accretion proxy. Divert a stated share of the
                # slab debit into the current upper belt, without amplifying it.
                deposited = .35*debit
                added = deposited*w.belt_m/w.belt_m.sum()
                te._apply_gain(w,added)
            else:
                added = np.zeros(g.shape)
            residual = (w.thickness_m.sum()-old.thickness_m.sum()
                        -b["created_thickness_m"]+debit-deposited)
            assert abs(residual)<.001
        host = (w.crust_type==1) & (w.crust_id//g.nx==24)
        ids = w.crust_id[host]
        assert np.array_equal(ids, 24*g.nx+np.arange(160,264))
        surface = w.elevation()
        for j,idx in enumerate(ids):
            pos = ((24-t)%g.nz,idx%g.nx)
            assert w.crust_id[pos] == idx
            rows.append(dict(t=t,id=idx,inland=j,z=pos[0],active=w.belt_m[pos],
                             added=added[pos] if t else 0,gain=w.thickness_m[pos]-38000,
                             elevation=surface[pos],
                             slab=debit if t else 0,retained=deposited,residual=residual if t else 0))
        if folder and t in (0,6,24,34,36,48):
            np.savez_compressed(folder/f"t{t}.npz",**vars(w),elevation_m=w.elevation())
    return rows


def arc():
    g = Grid(160,48)
    w,f = te.controlled_arc(g)
    rows = []
    for t in range(1,17):
        if t==13:
            f = replace(f,velocity_xz=np.zeros((2,2),int))
        w,b = te.advance(g,w,f)
        if t==12:
            ids = w.crust_id[w.arc_m>1000]
        tracked = np.isin(w.crust_id,ids) if t>=12 else w.arc_m>1000
        rows.append(dict(t=t,tracked=tracked.sum(),dry=(tracked&(w.elevation()>0)).sum(),
                         max_arc=w.arc_m.max(),thickness=w.thickness_m[tracked].sum(),
                         continental=w.crust_type[tracked].sum()))
    return rows


if __name__=="__main__":
    root = Path(sys.argv[1])
    root.mkdir(parents=True)
    for name,method,args in [
            ("A",collision,("A",)),("B",migration,()),("C",collision,("C",)),
            ("A-storage",collision,("A",True)),("A-control",collision,("A",False,True)),
            ("C-storage",collision,("C",True)),("B-shift",migration,(True,)),
            ("B-retain",migration,(False,True)),("B-both",migration,(True,True))]:
        start = perf_counter()
        folder = root/name
        folder.mkdir()
        rows = method(folder,*args)
        write_rows(folder/"ledger.csv",rows)
        (folder/"config.json").write_text(json.dumps(dict(name=name,parameters=args,
            grid=asdict(Grid(320,48)),datum=0,runtime_s=perf_counter()-start)))
        print(name,rows[-1],flush=True)
    write_rows(root/"arc.csv",arc())
