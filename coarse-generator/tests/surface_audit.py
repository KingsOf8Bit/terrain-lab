"""Independent surface inventory for the selected M15 sill and mouth IDs."""
from pathlib import Path
import sys

import numpy as np

from coarse_world.horizon import write_rows


def main(root):
    sampled, differences = [], []
    for name in ("2026", "half", "1103"):
        for arm in ("archive", "fixed", "area"):
            folder = root/arm/name
            a = np.genfromtxt(folder/"parcels.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
            for site in np.unique(a["site"]):
                t = {2759241: 96, 160883: 192, 145278: 24}[site]
                b = a[(a["site"] == site) & (a["step"] <= t)]
                # Each tracked material ID is unique and never re-created.
                offset = b["cover"] - b["cut"]
                gain = b["deposition"] - b["erosion"]
                np.testing.assert_allclose(offset[1:], (offset+gain)[:-1], atol=1e-8, rtol=0)
                np.testing.assert_allclose(b["pre"], b["base"]+offset, atol=1e-8, rtol=0)
                parts = {k: b[k].sum() for k in ("lake", "reach", "creep", "mouth")}
                assert abs(sum(parts.values())-b["deposition"].sum()) < 1e-8
                with np.load(folder/f"t{t}.npz") as checkpoint:
                    z, x = b["z"][-1], b["x"][-1]
                    assert checkpoint["crust_id"][z, x] == site
                    last = checkpoint["sediment_m"][z, x]-checkpoint["cut_m"][z, x]
                    assert abs(last-offset[0]-gain.sum()) < 1e-8
                sampled.append(dict(name=name, arm=arm, site=site, step=t, z=z, x=x,
                                    **parts, eroded=b["erosion"].sum(), net=last, base=b["base"][-1]))
            if arm != "archive":
                base = root/"archive"/name
                with np.load(base/"t192.npz") as old, np.load(folder/"t192.npz") as new:
                    differences.append(dict(name=name, arm=arm,
                        max_height_m=np.abs(old["elevation_m"]-new["elevation_m"]).max(),
                        changed_links=(old["receiver"] != new["receiver"]).sum(),
                        matching_png=(folder/"t192.png").read_bytes() == (base/"t192.png").read_bytes()))
    write_rows(root/"carriers.csv", sampled)
    write_rows(root/"differences.csv", differences)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
