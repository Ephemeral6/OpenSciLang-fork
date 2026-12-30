"""Restricted Hessian tests for free rigid bodies and free-gradient check."""
from time import perf_counter,process_time
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import eigvalsh
from coupling import read,frames,write_csv,POLICIES,setup,rigid,pose
from modes import hessian,internal,check


def run(folder,out):
    t,cpu=perf_counter(),process_time()
    info={r['frame']:r for r in read(out/'states.csv')}
    start=dict(frames(folder/'starts.xyz'))
    move={}
    for r in read(out/'selection.csv'):
        move[r['trial']]=dict(zip(POLICIES,setup(start[r['tag']],r)[2]))
    rng=np.random.default_rng(83019)
    rows=[]
    for key,x in frames(out/'coupled.xyz'):
        r=info[key]
        if r['policy']=='frozen':
            continue
        idx=move[r['trial']][r['policy']]
        n=len(x)
        g=pose(x[:,0],rigid(x),np.zeros(6*n),False)[1]
        peak=np.abs(g.reshape(2,n,3)[:,idx]).max()
        H=hessian(x,False)
        err=check(x,H,False,rng)
        if len(idx)==n:
            A,residual=internal(x,H)
        else:
            flat=np.arange(n*6).reshape(n,6)[idx].ravel()
            A=H[np.ix_(flat,flat)]
        lo=eigvalsh(A,subset_by_index=(0,0),check_finite=True)[0]
        rows.append(dict(frame=key,dimension=len(A),free_grad=peak,lowest=lo,gradient_difference=err))
        if not len(rows)%80:
            print('checked',len(rows),round(perf_counter()-t,2),flush=True)
    assert len(rows)==456
    write_csv(out/'curvature.csv',rows)
    print('minimum',min(r['lowest'] for r in rows),'max gradient',max(r['free_grad'] for r in rows),
          'direction',max(r['gradient_difference'] for r in rows),'wall',perf_counter()-t,'cpu',process_time()-cpu)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(*map(Path,sys.argv[1:3]))
