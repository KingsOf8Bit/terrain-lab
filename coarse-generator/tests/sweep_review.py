"""Review panel and assertions against the saved numeric arrays and ledgers."""
import csv
import json
from time import perf_counter

from matplotlib.figure import Figure
import numpy as np

from coarse_world.horizon import write_rows
from sweep_coverage import ROOT, history, read


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    start=perf_counter()
    plan=json.loads((ROOT/"plan.json").read_text())
    fig=Figure(figsize=(15,8.2),layout="constrained")
    axes=fig.subplots(2,3)
    colors=("#256685","#c66536","#418863")
    for i,name in enumerate(("legacy","verified")):
        data=rows(ROOT/name/"results.csv")
        if name=="verified":
            assert len(data)==45
            for row in data:
                for key in ("error_m","unsupported","numerical_removals","residual_m",
                            "unfulfilled_m","numerical_fills","collision"):
                    assert not float(row[key])
        y=[float(r["ocean0_m"])/1e6 for r in data if r["geometry"]=="straight"
           and float(r["drift_x"])==.4375 and float(r["drift_z"])==0]
        axes[0,0].bar(np.arange(3)+.35*i,y,.34,color=colors[i],label=name.capitalize())
    axes[0,0].axhline(10.08,color="#303038",ls="--",label="Analytic")
    axes[0,0].set(xticks=np.arange(3)+.175,xticklabels=["1","½","¼"],xlabel="Substep",ylabel="Thickness sum (million m)",
                  title="Drifting slab   /   48 units")
    axes[0,0].legend(fontsize=9)
    for i,seed in enumerate(plan["long"]):
        for arm in ("before","after"):
            folder=ROOT/arm/str(seed)
            stocks=read(folder,"stocks")
            t=np.arange(len(stocks))
            sea=np.array([s["sea"] for s in stocks])
            axes[0,1].plot(t,sea*100/np.prod(plan["grid"]),color=colors[i],lw=1.7,
                           ls="-" if arm=="after" else ":",label=str(seed) if arm=="after" else None)
            if seed==2026 and arm=="after":
                for k,c,label in zip(("dry","continental","continent_m"),colors,
                                     ("Dry area","Continental area","Continental volume")):
                    axes[0,2].plot(t,[s[k]*100/stocks[0][k] for s in stocks],lw=1.6,color=c,label=label)
    for ax,title,unit in zip(axes[0,1:],("Marine area   /   dotted original","2026   /   retained stocks"),
                             ("% of world","% of initial")):
        ax.set(xlabel="Time",title=title,ylabel=unit)
        ax.legend(fontsize=9)
    table=rows(ROOT/"geography.csv")
    means=[]
    for i,layout in enumerate(("Hierarchy","Clustered")):
        for t in plan["checkpoints"]:
            a=[r for r in table if int(r["t"])==t and r["layout"]==layout]
            assert len(a)==len(plan["long"])
            means.append(dict(layout=layout,t=t,**{k:np.mean([float(r[k]) for r in a])
                          for k in a[0] if k not in ("layout","seed","t","ranks","changed_motion")
                          and not k.endswith(("_x","_z"))}))
        for ax,key,title in zip(axes[1],("marine_ge48","land_ge32","largest"),
                                ("Offshore ≥48   /   % of marine area","Inland ≥32   /   % of dry area",
                                 "Largest component   /   % of dry area")):
            for seed in plan["long"]:
                a=[r for r in table if r["layout"]==layout and int(r["seed"])==seed]
                ax.plot(plan["checkpoints"],[100*float(r[key]) for r in a],lw=.8,alpha=.35,color=colors[i])
            ax.plot(plan["checkpoints"],[100*r[key] for r in means if r["layout"]==layout],
                    "-o",ms=4,lw=2.4,color=colors[i],label=layout)
            ax.set(xlabel="Time",title=title,xticks=plan["checkpoints"])
            ax.legend(fontsize=9)
    for ax in axes.flat:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.2)
        ax.set_axisbelow(True)
    fig.suptitle("Relative sweep and fixed-datum coverage   /   Bottom row starts at 30% dry, thin lines show individual seeds")
    fig.savefig(ROOT/"review.png",dpi=125)
    write_rows(ROOT/"means.csv",means)
    runtime=[]
    for path in sorted(ROOT.glob("**/history.json")):
        if "baseline" in path.parts:
            continue
        h=history(path.parent)
        if "arm" not in h:
            continue
        budget=read(path.parent,"budget")
        runtime.append(dict(folder=str(path.parent.relative_to(ROOT)),seconds=h["runtime_s"],
                            max_abs_residual_m=max(abs(r["residual_m"]) for r in budget)))
    write_rows(ROOT/"runtime.csv",runtime)
    print("Review seconds",perf_counter()-start)


if __name__=="__main__":
    main()
