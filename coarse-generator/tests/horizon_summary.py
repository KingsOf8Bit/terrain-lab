"""Compact visual comparison for the decision memo."""
import csv
from pathlib import Path
import numpy as np
from matplotlib.figure import Figure

ROOT=Path("../runs/m9")


def data(name):
    with (ROOT/f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


fig=Figure(figsize=(14,9),layout="constrained")
axes=fig.subplots(2,2)
colors=["#2f6485","#cd672a","#198170"]
for mode, title, color in zip(("fixed","epochs","sustained"),("Fixed","Turns every 6","Turns every 24"),colors):
    rows=[r for r in data("motion") if r["seed"]=="2026" and r["mode"]==mode]
    time=[int(r["t"]) for r in rows]
    for key,ls in (("net","-"),("travel",":")):
        axes[0,0].plot(time,[float(r[key]) for r in rows],marker="o",ms=3,ls=ls,lw=2,
                       color=color,label=title if ls=="-" else None)
axes[0,0].set(title="Seed 2026    /    Net displacement and dotted travel",xlabel="Elapsed model time",ylabel="Surviving original IDs, mean cells")
axes[0,0].legend()
rows=data("drift")
for i,color in enumerate(colors[:2]):
    axes[0,1].bar(np.arange(3)+i*.35,[float(r["subducted"]) for r in rows[i*3:i*3+3]],.34,
                  color=color,label=("Stationary overriding plate","Both plates drifting")[i])
axes[0,1].axhline(1440,color="#303038",ls="--",label="Expected from relative motion")
axes[0,1].set(xticks=np.arange(3)+.175,xticklabels=["1","½","¼"],title="Same convergence    /    Consumption over 48 units",
              xlabel="Numerical timestep",ylabel="Samples classified as subducted",ylim=(0,4150))
axes[0,1].legend(loc="upper left",fontsize=9)
for seed,color in zip(("42","137","2026","61"),colors+["#764788"]):
    r=[a for a in data("coverage") if a["arm"]=="draw" and a["mode"]=="epochs" and a["seed"]==seed]
    axes[1,0].plot([int(a["t"]) for a in r],[100*float(a["marine"]) for a in r],
                   marker="o",ms=4,color=color,label=seed,lw=2)
axes[1,0].set(title="Marine coverage    /    Each initial datum held fixed",xlabel="Elapsed model time",ylabel="Percent of all cells")
axes[1,0].legend(ncol=2)
r=data("layout")
a=np.array([100*float(q["far_48"]) for q in r]).reshape(-1,4)
for i,y in enumerate(a):
    axes[1,1].plot(range(4),y,color="#9bafbe",alpha=.8,lw=.8,marker=".",ms=6)
axes[1,1].plot(range(4),a.mean(0),color=colors[1],marker="o",lw=3,label="Mean across eight seeds")
axes[1,1].set(title="Initial dry area fixed at 30%    /    Open-water share",ylabel="Marine cells ≥48 cells offshore (%)",
              xticks=range(4),xticklabels=["Baseline","Wider sizes","Clustered","Both"])
axes[1,1].legend()
for ax in axes.flat:
    ax.spines[["right","top"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y",alpha=.22)
    ax.title.set_fontweight("bold")
fig.savefig(ROOT/"summary.png",dpi=115)
