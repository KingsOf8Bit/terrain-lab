"""Validate the published set against saved numerical fields and physical histories."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from PIL import Image

from coarse_world.render import elevation_style


def verify(root):
    with (root/"clean"/"manifest.csv").open() as stream:
        manifest = list(csv.DictReader(stream))
    assert len(manifest)==6 and {int(r["seed"]) for r in manifest}=={61,137,2026,718,1103,8441}
    for row in manifest:
        s = row["seed"]
        f = root/"traction"/s
        h = json.loads((f/"history.json").read_text())
        level = float(row["datum_m"])
        assert level==h["datum"]
        with np.load(f/"t192.npz") as w, Image.open(root/row["file"]) as im:
            e = w["elevation_m"]
            style = elevation_style(level)
            expected = style["cmap"](style["norm"](e),bytes=True)[...,:3]
            np.testing.assert_array_equal(np.asarray(im),expected)
            assert im.size==(512,512) and im.mode=="RGB"
        # When the daughter schedule is unchanged, check that passive
        # fragment runs also characterize the sustained-traction arm.
        if s not in ("61","137"):
            other = root/"moderate"/s
            ref = json.loads((other/"history.json").read_text())
            assert ref["states"]==h["states"]
            for t in (0,1,4,8,12,24,96,192):
                with np.load(f/f"t{t}.npz") as a,np.load(other/f"t{t}.npz") as b:
                    for key in set(a.files)-{"rift_damage"}:
                        np.testing.assert_array_equal(a[key],b[key])
        print(s, im.size, "pixel match", level)
    for file in root.glob("*tag-*.csv"):
        tag = np.genfromtxt(file,delimiter=",",names=True)
        assert np.max(np.abs(tag["residual"]))<.001
    print("Tag ledgers balanced")


if __name__=="__main__":
    verify(Path(sys.argv[1]))
