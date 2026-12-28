"""Common numerical coordinates with only the support moved.
An additional experiment after the first differing decisions were located.
"""
from pathlib import Path
from math import log
from time import perf_counter
import sys
import numpy as np
from numba import njit
from paired import IDS,SHIFTS,N,STEP,BOX,problem,prepare,target,seeds,sector,write
from boundary import density,licensed


@njit(nogil=True)
def fixed(origin,mask,d,seed,sweeps):
    # mask is the shift index: 0, 1 (omega), 2 (nu), 3 (both).
    # No copy moves or independence proposals. Accumulate a histogram of
    # Gamma, but also keep all second-half Gamma values for quantiles.
    np.random.seed(seed)
    x=origin.copy()
    n=len(x)
    h=n//2
    order=np.arange(n)
    z=np.empty(n)
    buddy=np.empty(n,dtype=np.int64)
    u=np.empty(n)
    lp=np.array([target(a,d) for a in x])
    accepted=0
    kept=np.empty((sweeps//40,n))
    chart=np.zeros(4,np.int64)
    trial=np.empty(6)
    row=0
    for j in range(sweeps):
        np.random.shuffle(order)
        for k in range(n):
            buddy[k]=np.random.randint(0,h)
            z[k]=.5*(1.+np.random.random())**2
            u[k]=np.random.random()
        for half in range(2):
            for k in range(half*h,(half+1)*h):
                p=order[k]
                q=order[(1-half)*h+buddy[k]]
                for l in range(6):
                    trial[l]=x[q,l]+z[k]*(x[p,l]-x[q,l])
                if not (licensed(trial[2],mask&1) and licensed(trial[3],mask&2)):
                    continue
                y=density(trial,d)
                if log(max(1.e-300,u[k]))<y-lp[p]+5*log(z[k]):
                    for l in range(6):
                        x[p,l]=trial[l]
                    lp[p]=y
                    accepted+=1
        if j>=sweeps//2 and (j+1)%20==0:
            for p in range(n):
                kept[row,p]=x[p,5]
                chart[sector(x[p,1])]+=1
            row+=1
    assert row==sweeps//40
    return kept,accepted,chart


def main(root,out):
    out.mkdir(parents=True,exist_ok=False)
    before=perf_counter()
    sweeps=400000
    for k in range(8):
        for i in (17,22,1):
            # Negative control: for 22 the common-coordinate witness went
            # through all 400000 sweeps with no split in each of eight runs.
            # Re-run all four charts for its first replicate only.
            if i==22 and k>0:
                continue
            data=problem(root,i)
            center,x=prepare(data,i,k)
            d=data[-1]
            seed=seeds(i,k)[3]
            for m,label in enumerate(SHIFTS):
                g,accepted,sector_counts=fixed(x,m,d,seed,sweeps)
                if m==0:
                    base=g.copy()
                equal=np.count_nonzero(base==g)
                if i==22:
                    assert equal==g.size
                a=np.r_[accepted/(sweeps*N),np.quantile(g,[.16,.5,.84]),(g>=0).mean(),
                        (g>=.02).mean(),(g>=.10).mean(),sector_counts/g.size,equal]
                h=np.bincount(np.floor((g.ravel()+1.)/STEP).astype(int),minlength=BOX)
                np.savez(out/f"{i:02d}_{k:02d}_{label}.npz",params=np.array([i,k,m]),
                         hist=h,result=a,seed=seed,base=center)
                print(i,k,label,"median",a[2],"elapsed",round(perf_counter()-before,1),flush=True)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
