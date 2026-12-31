"""Translation invariance probe. Two commands with the same normal approach."""
from time import perf_counter
from pathlib import Path
import numpy as np

from coarse_world.grid import Grid
from coarse_world.horizon import ledger, write_rows
from coarse_world.refinement import fractional_step
from coarse_world.tectonics import controlled_arc


def measure(dt, drift):
    grid=Grid(128,96)
    initial, f=controlled_arc(grid)
    v=np.array([[.3125+drift,0],[drift,0]])
    w=initial
    rem=np.zeros_like(v)
    total=dict(subducted=0, numerical_removals=0,numerical_fills=0,spreading_births=0)
    for _ in range(int(48/dt)):
        old,trace=w,{}
        w,b,rem=fractional_step(grid,old,f,v,dt,rem,trace)
        ledger(old,w,trace,b)
        for k in total:
            total[k]+=b[k]
    return dict(dt=dt,drift=drift,expected_consumption=15*grid.nz,**total,
                total_retained_original=int((w.birth_step==0).sum()),
                remaining_offset=float(abs(rem).max()))


if __name__=="__main__":
    start=perf_counter()
    rows=[measure(dt,d) for d in (0.,.4375) for dt in (1.,.5,.25)]
    write_rows(Path("../runs/m9/drift.csv"),rows)
    print("Drift seconds",perf_counter()-start)
