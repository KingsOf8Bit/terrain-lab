"""M22 controlled histories. Every arm goes through the normal forward solver."""
from dataclasses import asdict, replace
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from coarse_world import drainage, fluvial, tectonics as te
from coarse_world.arcs import arc_forcing
from coarse_world.fronts import configure
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.provinces import mantle
from coarse_world.render import clean_map
from coarse_world.review import account
from coarse_world.shortening import Processes
from coarse_world.subduction import Subduction
from coasts_metrics import shelves
from geography_metrics import gateways
from remnant_cases import arc, dock, surface

# Family, last step of relative motion, final step.
CASES = {
    "normal": ("sea", 28, 80), "oblique": ("sea", 28, 80),
    "cape": ("recess",42,80), "slide": ("recess",42,80),
    "weak": ("sea", 28, 80),
    "closed": ("sea", 42, 80), "mainland": ("sea", 28, 80),
    "collision_arc": ("sea", 42, 80),
    "belt": ("dock", 42, 144), "folds": ("dock", 42, 144),
    "coast": ("shelf", 32, 96), "settling": ("shelf", 32, 96),
    "sag": ("shelf", 32, 96), "trap": ("shelf", 32, 96),
    "graded": ("shelf", 32, 96),
    "intact": ("rift", 32, 72), "backarc": ("rift", 32, 72),
    "islands": ("ocean", 24, 64), "spread": ("ocean", 24, 64),
    "drift": ("mantle", 0, 80), "hotspot": ("mantle", 0, 80),
    "plateau": ("mantle", 0, 80),
}


def setup(family):
    if family == "dock":
        return dock()
    if family in ("mantle","ocean"):
        g = Grid(160, 96)
        w, f = arc(g)
        if family == "mantle":
            w.age_steps.fill(50)
        return g, w, f
    g = Grid(256, 128)
    z,x = np.indices(g.shape)
    host = (x>=128)&(x<222)
    owner = (x>=128).astype(np.int16)
    v = [[1,0],[0,0]]
    # Two projections of unequal reach separated by a marine embayment.
    front = 68+44*np.exp(-((z-32)/14.)**2)+30*np.exp(-((z-95)/11.)**2)
    island = (x>=35+6*np.sin(.1*z)) & (x<front) & (abs(z-64)<57)
    if family == "recess":
        # A recess opposite the southern horn only in oblique approach.
        dz = (z-9+64)%128-64
        host &= x>=128+22*np.exp(-(dz/18.)**2)
    if family == "rift":
        host &= abs(z-64)<42
        island[:] = False
        # Both controls have the same initial forearc owner and polarity.
        owner[(x>=128)&(x<166)&(abs(z-64)<48)] = 2
        v.append([0,0])
    land = host | island
    ids = z*g.nx+x
    root = 38000.+600*np.sin(.1*z)
    if family == "shelf":
        # Low platform seaward of an erodible shoulder. Same small highs
        # and crossing depressions in all four treatments.
        low = 32400.+420*np.cos(.16*z)+420*np.sin(.29*x+.1*z)+500*np.cos(.25*z)
        # Irregular thick outcrops on the initial low platform.
        for cx,cz,radius in ((207,38,4),(211,62,5),(191,78,6),(201,7,3)):
            dx,dz = g.displacement(x-cx,z-cz)
            low += 2050.*np.exp(-(dx*dx+dz*dz)/radius**2)
        root = np.where(host, low+(root-low)*np.clip((190-x)/18,0,1),root)
    w = te.World(0,owner,ids,np.where(land,240,120),land.astype(np.uint8),
                 np.where(land,root,7000.),np.zeros(g.shape),land.astype(np.uint8),
                 np.full(g.shape,-1),np.zeros(g.shape))
    f = te.Forcing(np.array(v),np.full(g.shape,7000.),ids,subduction=Subduction(),
                   arcs=arc_forcing(g,w,len(v),42),
                   processes=Processes(underthrust=True,distributed_rift=True))
    return g,te.layered(w),f


def history(name, details=None):
    family,stop,end = CASES[name]
    g,w,f = setup(family)
    a = configure(g,f.arcs,42,False,.16)
    if family == "rift":
        a = replace(a, supply_m=np.zeros_like(a.supply_m))
    if name == "weak":
        a = replace(a, mainland_window=(.6,1.6))
    f = replace(f, arcs=replace(a, mainland=name in ("mainland","collision_arc","weak"),
                                bank_spread=name=="spread"))
    plain = surface(g,w,6.)
    p = replace(plain.p, folds=name=="folds", shelf_settling=name=="settling",
                subsidence=name in ("sag","trap","graded"), platform_trap=name in ("trap","graded"),
                graded_reserve=name=="graded")
    h = fluvial.History(g,0.,w.elevation(),p,massifs=plain.massifs,arc_build_time=6.)
    start = w.original_m.sum()
    deleted = 0.
    for t in range(end+1):
        v = f.velocity_xz.copy()
        if t > stop:
            v[:] = [0,1] if family=="dock" else [1,0] if family=="mantle" else [0,0]
        elif name in ("oblique","slide"):
            v[0,1] = 1
        elif name=="backarc" and 9<=t<=24:
            v[2,0] = -1
        motion = replace(f, velocity_xz=v)
        tr,b = {},{}
        if t:
            old = w
            w,b = te.advance(g,old,motion,tr)
            deleted = account(old,w,tr,b,start,deleted)
            if family=="mantle":
                w.arc_m[:] = mantle(g,motion.site_id,t,hotspot=name=="hotspot",plateau=name=="plateau")
            h.advance(old,w,motion,tr,1,details=details)
        yield g,w,motion,h,tr,b


def save(root,name):
    start = perf_counter()
    path = root/"cases"/name
    path.mkdir(parents=True)
    family,stop,end = CASES[name]
    budget,records,commands = [],[],[]
    snapshots = sorted({0,8,16,24,28,32,42,48,stop,stop+1,end})
    for g,w,m,h,tr,b in history(name):
        t = w.step
        if t:
            budget.append(b)
            commands.append(m.velocity_xz.tolist())
        if t not in snapshots:
            continue
        d = drainage.route(h.height,0.,drainage.ocean_seed(h.base,0.),facets=True,channel_cells=50)
        layers = {k:v for k,v in vars(w).items() if k!="step"}
        layers["arc_target_m"] = layers.pop("arc_m")
        np.savez_compressed(path/f"t{t}.npz",elevation_m=h.height,**d,**layers,**h.fields(),
                            **{k:tr[k] for k in ("boundary_type","opening","repair","thickening_m") if t})
        clean_map(h.height,0.,path/f"t{t}.png")
        sea = d["marine"]
        v = h.volcanism.stock
        row = dict(t=t,dry=(h.height>0).sum(),peak=h.height.max(),max_rock=v.max(),
                   built=h.volcanism.added.sum(),stock=v.sum(),sediment=h.stock.sum(),
                   collision=b.get("collision",0),mixed=b.get("subducted",0)-b.get("ocean_ocean",0),
                   stretched=b.get("continental_splits",0),**shelves(h.height,sea)[0])
        if family in ("sea","recess"):
            # Follow the embayment in the frame of the incoming island.
            i = (64+(min(t,stop) if name in ("oblique","slide") else 0))%g.nz,120
            _,width,depth = gateways(h.height,sea,1)
            def access(bed):
                return drainage.connected(bed,0.,d["seeds"])[i]
            row.update(gate=sea[i],width_mouth=width[i],sill=depth[i],
                       no_lava=access(h.height-v),no_sediment=access(h.height-h.stock),
                       neither=access(h.height-h.stock-v),bed=h.height[i])
        records.append(row)
    for key,rows in (("budget",budget),("surface",h.rows),("volcanism",h.volcanism.rows),
                     ("series",records)):
        write_rows(path/(key+".csv"),rows)
    config = dict(name=name,grid=asdict(g),family=family,seed=42,datum=0.,snapshots=snapshots,
                  velocities=commands,stop=stop,end=end,surface=asdict(h.p),massifs=asdict(h.massifs.p),
                  subduction=asdict(m.subduction),processes=asdict(m.processes),arc_build_time=6.,
                  arc_centres=.16,mainland=m.arcs.mainland,window=m.arcs.mainland_window,bank_spread=m.arcs.bank_spread,
                  seconds=perf_counter()-start)
    (path/"config.json").write_text(json.dumps(config,indent=2))
    print(name,round(config["seconds"],2),records[-1],flush=True)


if __name__=="__main__":
    for name in sys.argv[2:] or CASES:
        save(Path(sys.argv[1]),name)
