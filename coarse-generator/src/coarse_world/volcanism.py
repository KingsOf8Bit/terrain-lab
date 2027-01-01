"""Experimental igneous construction on the surface history's carriers."""
import numpy as np


class Construction:
    """External igneous input, in metres of dense rock per equal-area cell.

    At a sustained contact, gross construction approaches the old active
    arc amplitude exponentially. Weaker or absent activity never removes
    material. Erosion does not recreate supply. The gross field enters the
    bed once, and the volcanic part of cumulative incision enters cut once.
    """

    def __init__(self, grid, build_time):
        if not np.isfinite(build_time) or build_time <= 0:
            raise ValueError("arc build time must be finite and positive")
        self.build_time = build_time
        self.gross = np.zeros(grid.shape)
        self.cut = np.zeros(grid.shape)
        self.added = np.zeros(grid.shape)
        self.last = np.zeros(grid.shape, dtype=np.int32)
        self.rows = []

    @property
    def stock(self):
        return self.gross - self.cut

    def advance(self, state, dt, loss, keep, target, *, mainland=False):
        # Source coordinates for retirement, destination coordinates for
        # construction. Repairs and births do not copy a neighbour's stock.
        stock = self.stock
        retired = np.bincount(loss[~keep], weights=stock[~keep], minlength=5)
        for a in (self.gross, self.cut, self.last):
            values = a[keep]
            a.fill(0)
            a[target] = values
        supply = state.arc_m
        self.added = -np.expm1(-dt/self.build_time) * np.maximum(supply-self.gross, 0.)
        self.gross += self.added
        self.last[supply > 0] = state.step
        self.row = dict(step=state.step, previous=stock.sum(), built=self.added.sum(),
                        retired=retired[1:].sum(), collision=retired[1], subducted=retired[2],
                        unsupported=retired[3], numerical=retired[4], eroded=0.)
        if mainland:
            self.row["continental_input"] = self.added[state.crust_type == 1].sum()

    def erode(self, bedrock):
        # Sediment cover has already been debited by the fluvial solver.
        # All eroded material, including this subset, enters its one load.
        removed = np.minimum(self.stock, bedrock)
        self.cut += removed
        self.row["eroded"] += removed.sum()

    def finish(self):
        b = self.row
        stock = self.stock
        error = b["previous"]+b["built"]-b["retired"]-b["eroded"]-stock.sum()
        if abs(error) > 1e-6 or stock.min() < -1e-8:
            raise RuntimeError("volcanic stock imbalance")
        b.update(remaining=stock.sum(), peak=stock.max(), error=error)
        self.rows.append(b)

    def fields(self):
        return dict(volcanic_m=self.stock, volcanic_gross_m=self.gross,
                    volcanic_cut_m=self.cut, volcanic_added_m=self.added,
                    last_arc_step=self.last)
