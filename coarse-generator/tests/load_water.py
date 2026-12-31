"""Track water, dry connections and basin escape routes on wrapped grids."""
import numpy as np
from matplotlib.figure import Figure

from coarse_world.connectivity import wrapped_labels
from coarse_world.horizon import write_rows
from coarse_world.water import distance_to_land, marine_mask, water_metrics, widest_routes
from load_metrics import fields, level, ROOT, PLAN, PILOT
from stock_basin import cut, component


def early():
    rows = []
    fig = Figure(figsize=(14,9),layout="constrained")
    axes = fig.subplots(3,5)
    times = [0,1,3,5,12]
    for i,arm in enumerate(("replay","local","process")):
        d = level(arm,2026)
        for t in PLAN["snapshots"]:
            w = fields(arm,2026,t)
            e = w["elevation_m"]
            dry = e>d
            sea = marine_mask(e,d)
            enclosed = ~dry & ~sea
            inland = distance_to_land(~dry)
            deep = inland>=32
            ocean_deep = dry & (distance_to_land(sea)>=32)
            clear = distance_to_land(dry)
            if t==0:
                start = deep
            ids = w["crust_id"]
            alive = (ids<ids.size) & start.ravel()[ids%ids.size]
            labels = wrapped_labels(dry)
            ranks = sorted(np.bincount(labels.ravel())[1:],reverse=True)
            survivors = sorted(np.bincount(labels[alive & dry])[1:],reverse=True)
            row = dict(arm=arm,t=t,dry=dry.sum(),marine=sea.sum(),enclosed=enclosed.sum(),
                       components=len(ranks),ranks=" ".join(map(str,ranks)),largest=ranks[0],
                       all_deep=deep.sum(),all_marine_deep=ocean_deep.sum(),
                       retired=start.sum()-alive.sum(),wet=(alive & ~dry).sum(),
                       deep=(deep & alive).sum(),marine_deep=(ocean_deep & alive).sum(),
                       pocket_only=(ocean_deep & ~deep & alive).sum(),
                       near_sea=(dry & ~ocean_deep & alive).sum(),
                       original_largest=survivors[0],largest_share=survivors[0]/(dry & alive).sum(),
                       split_over100=sum(k>=100 for k in survivors))
            # Same spatial window every time. Interpret strictly as a rift
            # measurement only near t=0, before appreciable translation.
            for key,mask in (("sea",sea),("pocket",enclosed)):
                wet = start & mask
                width = 2*clear[wet]-1
                row.update({key+"_cells":wet.sum(),key+"_ext":(wet & (w["extension"]>0)).sum(),
                            key+"_p50":np.median(width) if wet.any() else 0,
                            key+"_max":width.max(initial=0)})
            rows.append(row)
            if t in times:
                ax = axes[i,times.index(t)]
                a = np.select([sea,enclosed,deep,ocean_deep],[0,1,4,3],default=2)
                ax.imshow(np.array([[21,57,84],[232,96,71],[223,209,169],[242,165,58],[47,127,103]])[a],
                          interpolation="nearest")
                ax.set_title(f"{arm}  t={t}   {row['deep']:,} IDs")
                ax.set_axis_off()
    assert rows[1]["deep"]==3763 and rows[0]["deep"]==11475
    write_rows(ROOT/"early.csv",rows)
    fig.suptitle("Marine blue   •   enclosed coral   •   dry sand   •   ≥32 from sea only amber   •   ≥32 from all water green")
    fig.savefig(ROOT/"early.png",dpi=170)


def basins():
    rows = []
    fig = Figure(figsize=(13,9),layout="constrained")
    axes = fig.subplots(2,3)
    for i,arm in enumerate(("process","footprint")):
        for j,seed in enumerate(PILOT):
            e = fields(arm,seed,192)["elevation_m"]-level(arm,seed)
            sea = marine_mask(e,0)
            info,clear,_ = water_metrics(e>0)
            outer = sea & (clear>=.8*clear[sea].max())
            if not info["basins"]:
                ax = axes[i,j]
                ax.imshow(np.where(sea,-e,0),cmap="Blues",vmin=0,vmax=5600,interpolation="nearest")
                ax.set_title(f"{arm} {seed}    no candidate")
                ax.set_axis_off()
                rows.append(dict(arm=arm,seed=seed))
                write_rows(ROOT/"basins.csv",rows)
                continue
            c = info["basins"][0]
            centre = c["z"],c["x"]
            core = component(sea & (clear>(c["gateway_width"]+1)/2),centre)
            depth = np.where(sea,-e,0)
            escape,_ = widest_routes(depth,outer)
            peak = np.unravel_index((core*depth).argmax(),e.shape)
            sill = escape[peak]
            floor = component(depth>sill,peak)
            row = dict(arm=arm,seed=seed,**c,core=core.sum(),peak_z=peak[0],peak_x=peak[1],
                       depth=depth[peak],sill=sill,centre_depth=depth[centre],centre_sill=escape[centre],
                       floor=floor.sum(),floor_in_core=(core & floor).sum())
            for limit in (0,2000):
                faces,inside = cut(depth>limit,core,outer)
                row[f"faces{limit}"] = faces
                row[f"inside{limit}"] = inside.sum()
                if limit==0:
                    side = inside
            rows.append(row)
            np.savez_compressed(ROOT/f"basin-{arm}-{seed}.npz",core=core,outer=outer,depth=depth,
                                side=side,floor=floor,escape=escape)
            ax = axes[i,j]
            def centre_on(a):
                return np.roll(a,np.array(e.shape)//2-centre,(0,1))
            ax.imshow(centre_on(depth),cmap="Blues",vmin=0,vmax=5600,interpolation="nearest")
            for field,color in ((outer,"white"),(side,"tomato"),(core,"gold"),(floor,"lime")):
                ax.contour(centre_on(field),levels=[.5],colors=color,linewidths=.7)
            ax.set_title(f"{arm} {seed}    {c['basin_width']:.0f} / {c['gateway_width']:.0f} cells   •   {faces} deep faces")
            ax.set_axis_off()
            write_rows(ROOT/"basins.csv",rows)
    fig.suptitle("Core gold   •   outer white   •   minimum cut side red   •   floor below escape sill green")
    fig.savefig(ROOT/"basins.png",dpi=160)


if __name__=="__main__":
    early()
    basins()
