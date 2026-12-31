"""Cross-check the cohorts, inspect the offshore line, and assemble review sheets."""
import json
from pathlib import Path

import numpy as np
from PIL import Image
from matplotlib.figure import Figure

from coarse_world import tectonics
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from coarse_world.render import draw_map, elevation_style
from coarse_world.water import distance_to_land
from stock_atlas import parts
from stock_budget import read
from stock_geometry import interior
from stock_replay import ROOT


def sheet(name, files, columns):
    out = Image.new("RGB",(columns*550,len(files)//columns*305),"white")
    for i,path in enumerate(files):
        with Image.open(path) as image:
            image.thumbnail((550,305))
            out.paste(image,(i%columns*550,i//columns*305))
    out.save(ROOT/f"{name}.png")


def edge(ref):
    folder = ref/"after/2026"
    datum = json.loads((folder/"history.json").read_text())["datum"]
    with np.load(folder/"t192.npz") as end:
        w = dict(end)
    grid = Grid()
    _, f = tectonics.initialize(grid, 2026)
    d = parts(w)
    e = w["elevation_m"]
    dist = distance_to_land(e>datum)
    mask = (w["plate_id"]==5) & (w["birth_source"]==1)
    a,b = mask & (w["birth_step"]==96), mask & (w["birth_step"]==121)
    rows = []
    for z,x in zip(*np.where(a & np.roll(b,-1,1))):
        i = z,x
        j = z,(x+1)%grid.nx
        def ridge(idx):
            t,q = divmod(w["crust_id"][idx], e.size)
            iz,ix = divmod(q,grid.nx)
            loc = grid.index(ix-t,iz+t)
            assert f.ridge_thickness_m[loc]==w["thickness_m"][idx]
            return loc
        assert w["age_steps"][i]-w["age_steps"][j]==25
        left, right = ridge(i), ridge(j)
        rows.append(dict(z=z,x=x,clearance=min(dist[i],dist[j]),left_z=left[0],left_x=left[1],
                         right_z=right[0],right_x=right[1],delta_h=w["thickness_m"][j]-w["thickness_m"][i],
                         delta_e=e[j]-e[i],**{k:v[j]-v[i] for k,v in d.items()}))
    write_rows(ROOT/"edge.csv",rows)


def early():
    folder = ROOT/"2026"
    datum = json.loads((folder/"config.json").read_text())["matched"]
    fig = Figure(figsize=(14,7.8),layout="constrained")
    axes = fig.subplots(2,4)
    rows = []
    for j,t in enumerate((0,1,5,24)):
        with np.load(folder/f"daily/step{t}.npz") as data:
            w = dict(data)
        land = w["e"]>datum
        inland = distance_to_land(~land)
        deep = inland>=32
        if not t:
            start = deep
        # Cohort counts need IDs only. Intermediate daily records have no volume tags.
        row = interior(w,land,inland,start,None)
        rows.append(dict(t=t,dry=land.sum(),all_deep=deep.sum(),
                         **{k:v for k,v in row.items() if not k.startswith("tag")}))
        shift = 155,-138
        roll = lambda a: np.roll(a,shift,(0,1))
        ax = axes[0,j]
        draw_map(ax,roll(w["e"]-datum),f"t {t}     /     {land.mean():.1%} dry",**elevation_style(0))
        ax.contour(roll(deep),[.5],colors="white",linewidths=.75)
        ax = axes[1,j]
        ids = w["crust_id"]
        alive = (ids<ids.size) & start.ravel()[ids%ids.size]
        wet = ~land & ((w["extension"]>0) | np.isin(w["birth_source"], [1,2]))
        rgb = np.where(land[...,None], [.28,.35,.36], [.06,.13,.21])
        rgb[wet] = [.10,.55,.78]
        rgb[alive & ~land] = [.92,.24,.36]
        rgb[alive & land] = [1.,.72,.24]
        rgb[alive & deep] = [1.,1.,1.]
        draw_map(ax,roll(rgb),f"{row['deep']:,} original IDs still inland")
    fig.suptitle("Seed 2026    /    White outlines ≥32 inland    /    Initial interior IDs below    ·    white inland    ·    gold coastal    ·    red submerged\nBlue marks wet extended rock or new ocean floor")
    fig.savefig(ROOT/"early.png",dpi=125)
    write_rows(ROOT/"early.csv",rows)


def dry_summary(plan):
    rows = []
    for seed in plan["seeds"]:
        d = read(ROOT/str(seed)/"dry-origin.csv")
        f = read(ROOT/str(seed)/"flows.csv")
        s = read(ROOT/str(seed)/"stocks.csv")
        np.testing.assert_allclose(d["remaining"],d["dry"]+d["marine"]+d["enclosed"],atol=.001,rtol=0)
        np.testing.assert_allclose(d["remaining"]+np.cumsum(d["rejected"]+d["numeric"]),
                                   d["remaining"][0],atol=.001,rtol=0)
        np.testing.assert_allclose(d["dry"]+d["previously_wet_now_dry"],s["original_dry"],atol=.001,rtol=0)
        for name, choices in (("live",("thinned","thickened","both","unattributed")),
                              ("unchanged",("unattributed",))):
            expected = sum(f[k+"_"+u+"_dry"]-f[k+"_dry_"+u]
                           for k in choices for u in ("sea","isolated"))
            actual = sum(d[name+"_"+k][1:] for k in ("column","regional","transient"))
            np.testing.assert_array_equal(expected,actual)
        for t in plan["checkpoints"]:
            rows.append(dict(seed=seed,t=t,**{k:(d[k][t] if k in
                ("remaining","dry","marine","enclosed","previously_wet_now_dry") else d[k][:t+1].sum())
                for k in d.dtype.names if k!="t"}))
    write_rows(ROOT/"dry-summary.csv", rows)


if __name__=="__main__":
    plan = json.loads((ROOT/"plan.json").read_text())
    ref = Path(plan["reference"])
    previous = ["review","flux","patch",*(f"{k}-{s}" for k in
                ["debit","paired","profiles","regional"] for s in plan["seeds"])]
    sheet("prior",[ref/f"{name}.png" for name in previous],3)
    sheet("compare",sorted(ROOT.glob("cuts-*.png")),1)
    early()
    edge(ref)
    dry_summary(plan)
