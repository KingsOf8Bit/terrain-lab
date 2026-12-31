"""Independent shift, water and sediment checks against the M15 archive."""
import importlib.util
from pathlib import Path
import sys

from matplotlib.figure import Figure
import numpy as np

from coarse_world import drainage, fluvial
from coarse_world.grid import Grid
from coarse_world.horizon import write_rows
from test_surface_followup import floor_case, linked_case


def archived(root):
    spec = importlib.util.spec_from_file_location("archived", root/"m15-src/coarse_world/__init__.py")
    sys.modules["archived"] = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sys.modules["archived"])
    from archived import drainage as old, fluvial as river
    return old, river


def water_checks(d):
    # Independent incoming flux at each cell, with exactly one source per
    # nonmarine cell. Only check nonterminal transfers to avoid self-credit.
    q = d["runoff"]-d["loss"]
    r = d["receiver"].ravel()
    live = np.flatnonzero(r != np.arange(r.size))
    incoming = np.bincount(r[live], weights=q.ravel()[live], minlength=r.size)
    np.testing.assert_allclose(d["runoff"], incoming.reshape(q.shape)+(~d["marine"]))
    assert (q >= 0).all()
    active = d["overflow"] > 0
    np.testing.assert_array_equal(q[active], d["overflow"][active])
    np.testing.assert_array_equal(d["spill_to"][active], d["receiver"][active])
    assert q[d["marine"]].sum()+d["loss"].sum() == (~d["marine"]).sum()


def check(root):
    m15, river = archived(root)
    rows, out = [], root/"checks"
    out.mkdir(exist_ok=True)
    fig = Figure(figsize=(7, 6), layout="constrained")
    axes = fig.subplots(2, 2)
    for case in ("floor", "nested", "overflow", "1103", "2026"):
        if case.isdigit():
            with np.load(Path("../runs/m15/creep")/case/"t192.npz") as w:
                h, seeds = w["elevation_m"], w["seeds"]
                datum = float(np.load(Path("../runs/m15/frozen")/case/"t192.npz")["datum"])
            shift = (133, 257)
        else:
            h, seeds = (floor_case if case == "floor" else linked_case)((12, 16))
            datum, shift = 0., (-4, -4)
        loss = 1 if case == "overflow" else 6
        sites = np.arange(h.size).reshape(h.shape)
        def move(x):
            return np.roll(x, shift, (0, 1))
        def undo(x):
            return np.roll(x, tuple(-v for v in shift), (0, 1))
        for n, (arm, mod, model) in enumerate((("M15", m15, river), ("M16", drainage, fluvial))):
            d = mod.route(h, datum, seeds, loss)
            b = mod.route(move(h), datum, move(seeds), loss)
            water_checks(d)
            water_checks(b)
            if case.isdigit() and n == 0:
                with np.load(Path("../runs/m15/creep")/case/"t192.npz") as saved:
                    for k in d:
                        np.testing.assert_array_equal(d[k], saved[k])
            counts = {}
            for k in ("basin", "receiver", "outlet", "spill_to", "runoff", "loss",
                      "overflow", "marine", "lake_depth_m"):
                v = b[k]
                if k in ("basin", "receiver", "outlet", "spill_to"):
                    v = np.where(v < 0, -1, move(sites).ravel()[v])
                counts[k] = int((move(d[k]) != v).sum())
            if n:
                assert not any(counts.values()), counts
            maximum = 0.
            if case == "floor":
                g = Grid(*h.shape[::-1])
                for col, (elev, data) in enumerate(((h, d), (move(h), b))):
                    _, placed, _ = model.evolve(g, elev, datum, data, h*0, 1, model.Parameters.suspended())
                    if col:
                        placed = undo(placed)
                        maximum = np.abs(placed-original).max()
                    else:
                        original = placed
                    ax = axes[n, col]
                    a = placed[3:8, 3:8]
                    ax.imshow(a, cmap="Blues", vmin=0, vmax=115)
                    for z, x in np.ndindex(a.shape):
                        ax.text(x, z, f"{a[z,x]:.1f}", ha="center", va="center",
                                color="white" if a[z,x] > 70 else "black")
                    ax.set_title(f"{arm}   /   {'shift undone' if col else 'original cut'}")
                    ax.set_xticks([])
                    ax.set_yticks([])
                if n:
                    assert maximum < 1e-10
            rows.append(dict(case=case, arm=arm, **counts, floor_delta_m=maximum))
            np.savez_compressed(out/f"{case}-{arm}.npz", height=h, seeds=seeds, datum=datum,
                receiver=d["receiver"], basin=d["basin"], runoff=d["runoff"],
                outlet=d["outlet"], after_shift=undo(move(sites).ravel()[b["outlet"]]),
                overflow=d["overflow"], spill=d["spill_m"], lake=d["lake_depth_m"])
    fig.suptitle("Sediment deposited on the level floor (m)")
    fig.savefig(out/"floor.png", dpi=135)
    write_rows(out/"shifts.csv", rows)

    rows = []
    for path in sorted(Path("../runs/m15/fixture").glob("*.npz")):
        if path.stem.startswith("move"):
            continue
        with np.load(path) as a:
            h = a["elevation_m"]
            d = drainage.route(h, 0, a["seeds"], float(a["loss_rate"]))
            water_checks(d)
            np.testing.assert_array_equal(d["marine"], a["marine"])
            for field in ("loss", "overflow"):
                assert d[field].sum() == a[field].sum()
            rows.append(dict(case=path.stem, sea=d["marine"].sum(),
                             released=d["overflow"].sum(), retained=d["loss"].sum(),
                             marine_runoff=d["runoff"][d["marine"]].sum()))
    write_rows(out/"fixtures.csv", rows)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
