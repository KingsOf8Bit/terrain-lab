"""Matched M21 review. Use the same coastal and hydrology screens as M20."""
from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.render import clean_map
from belts_metrics import streaks
from coasts_metrics import components, reduce4, shelves
from coasts_review import fields, mouths, topology, STEPS
from drainage_review import compare_routes, totals
from inland_probe import diagnose, relief
from remnant_review import budget


def regions(h, scale):
    # Match effective widths (3 and 5 reduced pixels approximate 11 and
    # 21 native ones). Counts are expressed as native area equivalents.
    inland = ndimage.minimum_filter(h, 21 if scale==1 else 5, mode="wrap")>0
    r = relief(h,11 if scale==1 else 3)
    mid = inland & (h>=800) & (h<1800)
    gentle = mid & (r<=600)
    labels = wrapped_labels(gentle, diagonal=False)
    sizes = np.bincount(labels.ravel())[1:]*scale**2
    return dict(inland=inland.sum()*scale**2, mid=mid.sum()*scale**2,
                median=np.median(r[mid]) if mid.any() else None,
                gentle=gentle.sum()*scale**2, largest=sizes.max(initial=0),
                patches=(sizes>=64).sum(), broad=sizes[sizes>=64].sum(),
                steep=(mid & (r>=1000)).sum()*scale**2),labels


def inspect(root, s, arm):
    ref, folder = root/"control"/s, root/arm/s
    out = root/"analysis"/s/arm
    out.mkdir(parents=True, exist_ok=True)
    tables = defaultdict(list)
    a,b = [json.loads((p/"history.json").read_text()) for p in (ref,folder)]
    for k in ("settings","options","states","events","datum","surface_model","massif_model",
              "pitch","dt","turn","snapshots","lake_loss"):
        assert a[k]==b[k],k
    for k,v in a["args"].items():
        if k not in ("out","basement"):
            assert b["args"][k]==v,k
    assert (ref/"budget.csv").read_bytes()==(folder/"budget.csv").read_bytes()
    v,ledger = budget(folder)
    tables["volcano"].append(v)
    tables["budget"].append(totals(folder,b))
    tables["zones"] = diagnose(folder,STEPS)
    for t in STEPS:
        d = fields(folder,t,b["datum"])
        ctrl = d if arm=="control" else fields(ref,t,b["datum"])
        h,sea = d["h"],d["marine"]
        if t:
            np.testing.assert_allclose(d["volcanic_m"].sum(),ledger["remaining"][t-1])
        with np.load(folder/f"t{t}.npz") as w, np.load(ref/f"t{t}.npz") as c:
            support = w["basement_support_m"] if "basement_m" in w else np.zeros_like(h)
            if arm!="control":
                for k in ("crust_id","crust_type","plate_id","seed_province","thickness_m",
                          "extension","uplift_m","original_m","arc_target_m","volcanic_gross_m"):
                    np.testing.assert_array_equal(w[k],c[k])
                np.testing.assert_allclose(w["reference_m"], c["reference_m"]+support,atol=1e-8)
                assert not w["basement_m"][w["crust_type"]==0].any()
            np.testing.assert_allclose(w["reference_m"]+w["massif_m"]+w["volcanic_gross_m"],
                                       d["tectonic_m"], atol=1e-8)
        clean_map(d["elevation_m"],b["datum"],out/f"t{t}.png")
        stats,labels,sites,groups = components(d)
        if t:
            topology(tables,d,ctrl,labels,sites,groups)
            mouths(tables,d,ctrl)
        native,patch = regions(h,1)
        if t==192:
            assert (folder/"t192.png").read_bytes()==(out/"t192.png").read_bytes()
            for z in range(4):
                for x in range(4):
                    down,idx = regions(reduce4(h,z,x),4)
                    cover = np.roll(idx.repeat(4,0).repeat(4,1),(-z,-x),(0,1))
                    mask = (patch>0)
                    tables["phases"].append(dict(z=z,x=x,**down,overlap=(mask&(cover>0)).sum()))
        rock = ctrl["tectonic_m"]-b["datum"]
        high = (rock>2000)&ndimage.minimum_filter(rock>0,21,mode="wrap")
        wet = d["lake_depth_m"]>0
        band = sea & (h>=-500)
        raised = band & (h-d["volcanic_m"] < -500)
        sh,_ = shelves(h,sea)
        old = sites if t!=192 else tables["sites"]
        small = [p for p in old if p["kind"]=="volcanic" and 4<=p["area"]<16]
        tables["coast"].append(dict(t=t, **stats,small=len(small),
            small_hits=sum(p.get("separate",0) for p in small) if t==192 else None,
            band500=band.sum(),direct_volcanic=raised.sum(),**sh))
        tables["maps"].append(dict(t=t,dry=(h>0).sum(),marine=sea.sum(),**native,
            raised=(support>400).sum(),depressed=(support< -150).sum(),
            grooves=streaks(d["cut_m"]-d["sediment_m"],~sea).sum(), lakes=wet.sum(),
            high_lakes=(wet&high).sum(), **compare_routes(ctrl,d)))
    for k,rows in tables.items():
        if rows:
            write_rows(out/(k+".csv"),rows)
    print(s, arm, round(b["runtime_s"],2),tables["maps"][-1],flush=True)


if __name__=="__main__":
    for arm in sys.argv[3:]:
        inspect(Path(sys.argv[1]),sys.argv[2],arm)
