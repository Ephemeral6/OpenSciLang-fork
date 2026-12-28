"""First split in literal floating-point coordinates on the actual angle charts."""
from math import log
from pathlib import Path
import sys
import numpy as np
from numba import njit

from paired import IDS,SHIFTS,problem,prepare,translated,target,write,seeds
from boundary import membership


@njit(nogil=True)
def divergence(first,other,d,seed,shift,limit):
    np.random.seed(seed)
    x=first.copy()
    y=other.copy()
    lx=np.array([target(a,d) for a in x])
    ly=np.array([target(a,d) for a in y])
    n=len(x)
    h=n//2
    order=np.arange(n)
    z=np.empty(n)
    u=np.empty(n)
    buddy=np.empty(n,dtype=np.int64)
    a=np.empty(6)
    b=np.empty(6)
    for step in range(limit):
        np.random.shuffle(order)
        for j in range(n):
            buddy[j]=np.random.randint(0,h)
            z[j]=.5*(1.+np.random.random())**2
            u[j]=np.random.random()
        for half in range(2):
            for j in range(half*h,(half+1)*h):
                p=order[j]
                q=order[(1-half)*h+buddy[j]]
                for k in range(6):
                    a[k]=x[q,k]+z[j]*(x[p,k]-x[q,k])
                    b[k]=y[q,k]+z[j]*(y[p,k]-y[q,k])
                l=target(a,d)
                r=target(b,d)
                ll=l-lx[p]+5*log(z[j])
                rr=r-ly[p]+5*log(z[j])
                t=log(max(1.e-300,u[j]))
                if (t<ll)!=(t<rr):
                    # Attribute only exact support changes to angular bounds.
                    # If both targets are finite, the first divergent decision
                    # has occurred away from an angular exclusion.
                    allowed1=max(abs(a[2]),abs(a[3]))<360.
                    allowed2=max(abs(b[2]),abs(b[3]))<360.
                    err=0.
                    for k in range(6):
                        err=max(err,abs(a[k]-(b[k]+first[p,k]-other[p,k])))
                    return (step+1,j+1,p,q,allowed1,allowed2,t<ll,t<rr,err,
                            abs(a[5]-b[5]),t,ll,rr,a[2],a[3],b[2],b[3])
                if t<ll:
                    x[p]=a
                    y[p]=b
                    lx[p]=l
                    ly[p]=r
    return (0,0,-1,-1,True,True,False,False,0.,0.,0.,0.,0.,0.,0.,0.,0.)


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    records=[]
    for i in IDS:
        data=problem(root,i)
        r,_,d=data
        for k in range(8):
            center,origin=prepare(data,i,k)
            seed=seeds(i,k)[3]
            if k==0:
                assert divergence(origin,origin,d,seed,0,1000)[0]==0
            for code,name in enumerate(SHIFTS[1:],1):
                b=translated(origin,name)
                a=divergence(origin,b,d,seed,code,10000)
                if a[0]==0:
                    tag="same"
                elif a[4]!=a[5]:
                    tag="angle"
                elif np.isfinite(a[11]) and np.isfinite(a[12]):
                    tag="finite"
                else:
                    tag="other"
                print(i,k,name,a[0],tag,flush=True)
                row=[int(x) if isinstance(x,bool) else x if np.isfinite(x) else "" for x in a]
                records.append([i,k,name,tag,*row])
    write(out/"floating.csv","pilot rep translation event sweep proposal walker partner "
          "allowed_original allowed_shift accepted_original accepted_shift max_gap gamma_gap "
          "log_u log_ratio_original log_ratio_shift original_omega original_nu shift_omega shift_nu",records)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
