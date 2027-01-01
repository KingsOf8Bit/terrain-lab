"""Audit case and ordinary ledgers, ablations, phase survival and the recut."""
from pathlib import Path
import json
import sys

import numpy as np
from PIL import Image

from coarse_world.horizon import write_rows
from coasts_views import read
from province_cases import CASES


def verify(root):
    def numbers(folder,key):
        return np.genfromtxt(folder/f"{key}.csv",delimiter=",",names=True)
    rows = []
    paths = [root/"cases"/name for name in CASES]
    paths.extend(root/r["arm"]/r["seed"] for r in read(root/"summary.csv"))
    paths.append(root/"fine"/"2026")
    for path in paths:
        c = json.loads((path/"config.json").read_text())
        t = c.get("end",192)
        v,b,f = (numbers(path,k) for k in ("volcanism","budget","surface"))
        assert len(b)==len(v)==len(f)==t
        np.testing.assert_allclose(v["retired"],v["collision"]+v["subducted"]+v["unsupported"]+v["numerical"])
        assert np.min(f["offshore"])>=-1e-6
        assert abs(b["original_residual"]).max()<.001
        assert abs(b["combined_residual"]).max()<.001
        for error in (v["error"],f["stock_error"],f["residual"]):
            assert abs(error).max()<1e-6
        lava = v["built"].sum()-v["retired"].sum()-v["eroded"].sum()
        stock = (f["mobilized"]-f["offshore"]-f["unresolved"]-f["recycled"]-f["retired"]).sum()
        with np.load(path/f"t{t}.npz") as d:
            np.testing.assert_allclose(d["volcanic_m"].sum(),lava,rtol=0,atol=1e-5)
            np.testing.assert_allclose(d["sediment_m"].sum(),stock,rtol=0,atol=1e-5)
            np.testing.assert_array_equal(d["volcanic_gross_m"]-d["volcanic_cut_m"],d["volcanic_m"])
            assert np.isfinite(d["elevation_m"]).all()
            terrace = d["marine"] & (abs(d["elevation_m"]-c["datum"]+85.)<=.01)
        seconds = c.get("seconds")
        if seconds is None:
            seconds = json.loads((path/"history.json").read_text())["runtime_s"]
        rows.append(dict(run=str(path.relative_to(root)),seconds=seconds,steps=t,
            tectonic=max(abs(b["combined_residual"])),input=v["built"].sum(),
            retirement=v["retired"].sum(),eroded=v["eroded"].sum(),lava=lava,sediment=stock,
            offshore=f["offshore"].sum(),volcanic_error=lava-v["remaining"][-1],
            sediment_error=stock-f["stock"][-1],terrace=terrace.sum(),
            **{k:b[k].sum() for k in ("collision","subducted","numerical_fills","numerical_removals")}))
    write_rows(root/"audit.csv",rows)
    for case in ("normal","mainland","closed","collision_arc","cape","slide"):
        expected = case in ("normal","mainland","slide")
        last = read(root/"cases"/case/"series.csv")[-1]
        assert all(last[k]==str(expected) for k in ("gate","no_lava","no_sediment","neither"))
    for name in ("mainland","collision_arc","hotspot","plateau"):
        v = numbers(root/"cases"/name,"volcanism")
        stop = {"hotspot":48,"plateau":24}.get(name,CASES[name][1])
        assert not v["built"][stop:].any() and v["remaining"][-1]>0
    src = np.load(root/"sources.npz")
    np.testing.assert_allclose(src["source"].sum(),src["capture"].sum())
    a = np.asarray(Image.open(root/"analysis/2026/platform/t96.png"))
    b = np.asarray(Image.open(root/"t96-cut.png"))
    np.testing.assert_array_equal(b,np.roll(a,(64,-128),(0,1)))
    print(len(rows),"balanced histories. Verified shutoffs, gateway ablations, capture and wrap cut.")


if __name__=="__main__":
    verify(Path(sys.argv[1]))
