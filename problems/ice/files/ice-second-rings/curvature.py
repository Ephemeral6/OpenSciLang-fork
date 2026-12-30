"""Additional post-scan curvature diagnostics on saved geometries."""
from pathlib import Path
from time import perf_counter,process_time
import sys
import numpy as np
from scipy.linalg import eigvalsh
from second import read
from modes import frames,hessian,internal,check
from rings import write_csv


def run(source):
    tic,cpu=perf_counter(),process_time()
    rng=np.random.default_rng(2091)
    rows=[]
    for key,x in frames(source/'paths.xyz'):
        H=hessian(x,False)
        err=check(x,H,False,rng)
        A,r=internal(x,H)
        lo,hi=eigvalsh(A,subset_by_index=(0,1))
        assert err<2.e-5
        rows.append(dict(trial=key,lowest=lo,second=hi,discrepancy=err,rigid=r))
        if len(rows)%150==0:
            print(len(rows),round(perf_counter()-tic,2),"s",flush=True)
    assert len(rows)==606
    write_csv(source/'modes2.csv',rows)
    print("smallest",min(t["lowest"] for t in rows),"max check",max(t["discrepancy"] for t in rows),
          "wall",perf_counter()-tic,"CPU",process_time()-cpu)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]))
