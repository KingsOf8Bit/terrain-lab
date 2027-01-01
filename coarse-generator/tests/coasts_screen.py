import sys,json
from pathlib import Path
import numpy as np
from coasts_metrics import components,straight,shelves
for s in sys.argv[2:]:
    for path in sorted(Path(sys.argv[1]).glob(f"*/{s}/t192.npz")):
        arm=path.parents[1].name
        p=path.parent
        d=dict(np.load(path))
        d.update(t=192,h=d['elevation_m']-json.loads((p/'config.json').read_text())['datum'])
        v=np.genfromtxt(p/'volcanism.csv',names=True,delimiter=',')
        stats,_,sites,groups=components(d)
        print(s,arm,round(v["built"].sum()/1e6,2),*straight(-d["trench_m"]).values(),*stats.values(),*shelves(d["h"],d["marine"])[0].values())
        print('volcanic areas', sorted([int(r["area"]) for r in sites if r['kind']=='volcanic'],reverse=True)[:12])
