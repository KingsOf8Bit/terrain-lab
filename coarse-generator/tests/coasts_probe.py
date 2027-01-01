from pathlib import Path
import sys,json
import numpy as np
from scipy.ndimage import maximum_filter, minimum_filter
for s in ("1103","2026"):
    p=Path(sys.argv[1])/s
    datum=json.loads((p/"config.json").read_text())["datum"]
    for t in (0,24,96,192):
        d=np.load(p/f"t{t}.npz")
        h=d["elevation_m"]-datum
        sea=d["marine"]
        shallow=sea & (h>=-200)
        gentle=maximum_filter(h,5,mode="wrap")-minimum_filter(h,5,mode="wrap")<=100
        if t==0:
            ids=d["crust_id"][shallow&gentle]
        live=np.isin(d["crust_id"],ids)
        print(s,t,"shallow/gentle",shallow.sum(),(shallow&gentle).sum(),"original gentle alive, still gentle, deep, dry",live.sum(),(live&shallow&gentle).sum(),(live&sea&(h<-200)).sum(),(live&(h>0)).sum())
        for lo,hi in ((0,200),(200,1000),(1000,2000)):
            m=sea&(-h>lo)&(-h<=hi)&(d["crust_type"]==1)
            print(lo,hi,m.sum(),"median stock, extension",np.round([np.median(d[k][m]) for k in ("sediment_m","extension")],2))
