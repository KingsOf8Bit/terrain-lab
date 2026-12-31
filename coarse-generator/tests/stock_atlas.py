"""Locate open ocean discontinuities in the preserved raw endpoint."""
import json
import numpy as np
from matplotlib.figure import Figure
from coarse_world.tectonics import _triangular_mean
from coarse_world.water import distance_to_land
from stock_replay import ROOT, Path


def parts(data):
    ocean=data["crust_type"]==0
    depth=np.where(ocean,-4800.,0.)
    age=np.where(ocean,2600*np.exp(-data["age_steps"].astype(float)/75),0.)
    h=data["thickness_m"].astype(float)
    relief=np.where(ocean,.5*(h-7000),.14*(h-32000))
    return dict(reference=_triangular_mean(depth,1),thermal=_triangular_mean(age,1),
                thickness=_triangular_mean(relief,1),arc=data["arc_m"],belt=data["belt_m"],
                trench=data["trench_m"])


if __name__=="__main__":
    folder=Path("../runs/m10/after/2026")
    with np.load(folder/"t192.npz") as w:
        e=w["elevation_m"]
        d=parts(w)
        np.testing.assert_allclose(sum(d.values()),e,atol=1e-9)
        h=json.loads((folder/"history.json").read_text())
        clear=distance_to_land(e>h["datum"])
        fig=Figure(figsize=(13,9),layout="constrained")
        for ax,(field,title,lo,hi,cmap) in zip(fig.subplots(2,3).flat,(
            (e,"Raw elevation",-5000,-2000,"ocean"),(w["age_steps"],"Age",0,200,"inferno"),
            (w["thickness_m"],"Thickness",6000,8000,"viridis"),
            (w["plate_id"],"Plate",0,19,"tab20"),(w["birth_source"],"Source",0,4,"tab10"),
            (clear,"Offshore",0,96,"Blues"))):
            ax.imshow(field,interpolation="nearest",cmap=cmap,vmin=lo,vmax=hi)
            ax.set_title(title)
            ax.set_xticks(range(0,512,64))
            ax.set_yticks(range(0,512,64))
            ax.grid(alpha=.2)
        fig.savefig(ROOT/"atlas.png",dpi=100)
