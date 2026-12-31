"""Reconcile fixed-datum surface area with occupied cells and ancestry."""

import numpy as np
from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.water import distance_to_land, marine_mask
from load_metrics import ROOT, CASES, folder, level, history


def audit():
    rows,changes,splits = [],[],[]
    for arm,seed in CASES+[("replay",2026)]:
        if arm in ("after","cluster-old"):
            continue
        base = "process" if arm in ("footprint","broad","ridge") else ("cluster-old" if arm=="cluster" else "after")
        if not folder(base,seed).exists():
            base = arm
        def events(name):
            return [(e["step"],e["parent"],e["cells"]) for e in history(name,seed)["events"] if e["kind"]=="split"]
        aa,bb = events(arm),events(base)
        steps = set(aa)^set(bb)
        splits.append(dict(arm=arm,seed=seed,base=base,first_split_difference=min(steps)[0] if steps else None,
                           actual=str(aa),reference=str(bb)))
        d = level(arm,seed)
        f = np.genfromtxt(folder(arm,seed)/"budget.csv",delimiter=",",names=True)
        for t in (0,24,96,192):
            with np.load(folder(arm,seed)/f"t{t}.npz") as data:
                w = dict(data)
            dry = w["elevation_m"]>d
            sea = marine_mask(w["elevation_m"],d)
            if arm=="footprint":
                np.savez_compressed(folder(arm,seed)/f"fixed{t}.npz",datum_m=d,dry=dry,marine=sea,
                                    enclosed=~dry & ~sea,depth_m=np.maximum(0,d-w["elevation_m"]))
            rock = w["crust_type"]==1
            upper = w["thickness_m"]*rock
            lower = w.get("buried_m",np.zeros_like(upper))
            if not t:
                start = rock.sum()
                initial = upper.sum()
            fluxes = {k:int(f[k][:t].sum()) for k in ("collision","numerical_continental_loss","continental_splits","repair_continental","breakup_cells")}
            assert start+fluxes["continental_splits"]+fluxes["repair_continental"]-fluxes["collision"]-fluxes["numerical_continental_loss"]==rock.sum()
            assert np.allclose(initial+sum(f[k][:t].sum()*s for k,s in (
                ("numerical_continent_m",-1),("repair_continent_m",1),("cap_loss_m",-1),("lower_deleted_m",-1))
                if k in f.dtype.names),upper.sum()+lower.sum(),rtol=0,atol=.001)
            row = dict(arm=arm,seed=seed,t=t,datum=d,dry=dry.sum(),marine=sea.sum(),enclosed=(~dry & ~sea).sum(),
                rock=rock.sum(),drowned=(rock & ~dry).sum(),dry_ocean=(dry & ~rock).sum(),**fluxes,
                active=upper.sum(),lower=lower.sum(),all_crust=w["thickness_m"].sum()+lower.sum(),
                rejection=f["cap_loss_m"][:t].sum())
            for label,mask in (("all",rock),("dry",dry),("marine",sea),("enclosed",~dry & ~sea)):
                for k in ("original_m","buried_original_m"):
                    row[label+"_"+k] = w[k][mask].sum() if k in w else None
            rows.append(row)
            if t==192 and arm=="footprint":
                with np.load(folder("process",seed)/"t192.npz") as ref:
                    old = ref["elevation_m"]>d
                change = dry & ~old
                inland = distance_to_land(~dry)
                sizes = wrapped_labels(dry)
                big = np.bincount(sizes.ravel())[sizes]>=1024
                changes.append(dict(seed=seed,gained=change.sum(),lost=(old & ~dry).sum(),
                    ocean=(change & ~rock).sum(),continent_low_gain=(change & rock & (w["uplift_m"]<1400)).sum(),
                    high_gain=(change & (w["uplift_m"]>=1400)).sum(),large_component=(change & big).sum(),
                    within8=(change & (inland<8)).sum(),beyond16=(change & (inland>=16)).sum(),
                    beyond32=(change & (inland>=32)).sum()))
    write_rows(ROOT/"audit.csv",rows)
    write_rows(ROOT/"footprint-change.csv",changes)
    write_rows(ROOT/"splits.csv",splits)


if __name__=="__main__":
    audit()
