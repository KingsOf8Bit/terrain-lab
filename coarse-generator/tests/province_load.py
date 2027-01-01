"""Attribute the additional plume deposits back to this step's entrainment sites."""
from pathlib import Path
import sys

import numpy as np
from coarse_world import drainage, fluvial
from coarse_world.horizon import write_rows
from province_cases import history


def sources(g, d, details, steps):
    # Undo mixing in reverse order. The wet-face walk is symmetric,
    # hence its adjoint is another walk with exactly the same barriers.
    def ratio(a,b):
        return np.divide(a,b,out=np.zeros_like(b),where=b>0)
    capture = ratio(details["capture"],details["plume"])
    fraction = fluvial._plume(capture.reshape(g.shape),d["marine"],steps).ravel()
    r,alt,share = (d[k].ravel() for k in ("receiver","secondary","secondary_share"))
    erosion,out = details["channel_erosion"],details["outgoing"]
    incoming = erosion.copy()
    moving = np.where(r!=np.arange(r.size))[0]
    drainage.scatter(incoming,out[moving],moving,r,alt,share)
    passed = ratio(out,incoming)
    for i in reversed(list(drainage.batches(r,alt))):
        fraction[i] = passed[i]*((1-share[i])*fraction[r[i]]+share[i]*fraction[alt[i]])
    return (fraction*erosion).reshape(g.shape)


def audit(root):
    details,rows = {},[]
    for g,w,m,h,tr,b in history("trap",details):
        if not w.step:
            total = np.zeros(g.shape)
            store = total.copy()
            continue
        # Retain the exact pre-incision graph to preserve routing ties.
        d = details["graph"]
        tag = sources(g,d,details,h.p.plume_steps)
        placed = details["capture"].reshape(g.shape)
        np.testing.assert_allclose(tag.sum(),placed.sum(),atol=1e-7)
        total += tag
        store += placed
        rows.append(dict(t=w.step,extra=placed.sum(),eastern=placed[:,180:].sum(),
                         source_shoulder=tag[:,165:190].sum(),uplifted=tag[w.uplift_m>500].sum(),
                         source_west=tag[:,:165].sum(),source_east=tag[:,190:].sum(),
                         offshore=h.rows[-1]["offshore"],stock=h.stock[:,180:220].sum()))
    np.testing.assert_array_equal(h.height,np.load(root/"cases/trap/t96.npz")["elevation_m"])
    write_rows(root/"sources.csv",rows)
    np.savez_compressed(root/"sources.npz",source=total,capture=store)


if __name__=="__main__":
    audit(Path(sys.argv[1]))
