"""Direct quadratic evaluation on artificial tables, including adjacent transitions."""
from itertools import combinations
from pathlib import Path
from math import comb
import sys
from time import monotonic
import numpy as np
from driver import solve,TOL,save


def literal(n,t,arr):
    # For each size, build actual disjoint groups directly from bit vectors.
    A,U,B,V=arr
    ids=np.arange(1<<n)
    x=((ids[:,None]>>np.arange(n))&1).astype(float)
    weights=x.sum(axis=1)
    i,j=np.triu_indices(n,1)
    vectors=x[:,i]*x[:,j]
    tests=ids[weights==t]
    target=vectors[tests]/comb(t,2)
    prev=None
    records=[]
    for m in range(2,n-t+1):
        train=ids[weights==m]
        w=vectors[train]/comb(m,2)
        a,b=np.where((train[:,None]&tests[None,:])==0)
        def gains(G,H):
            return ((w @ G)*w).sum(axis=1)[a]-(w @ H @ target.T)[a,b]
        e,u=gains(A,B),gains(U,V)
        good=(e>TOL)&(u>TOL)
        labels=np.zeros((1<<n,len(tests)),dtype=bool)
        labels[train[a],b]=good
        keep=0
        if prev is not None:
            for r in range(n):
                bit=1<<r
                g=train[train&bit>0]
                keep+=int((prev[g^bit]&labels[g]).sum())
        prev=labels
        records.append(dict(m=m,tests=len(tests),splits=len(a),
                            edge=int((e>TOL).sum()),ring=int((u>TOL).sum()),
                            both=int(good.sum()),retained=keep))
    return records


def controls(exe):
    rng=np.random.Generator(np.random.PCG64(123012))
    checks=[]
    for n,t in [(10,5),(10,2),(11,5),(12,5),(12,2)]:
        size=comb(n,2)
        shape=(size,size)
        z,o=np.zeros(shape),np.ones(shape)
        for mode,arr in [("win",(o,o,z,z)),("lose",(z,z,o,o)),
                         ("zero",(o,o,o,o)),("opposite",(o,z,z,o)),
                         ("random",tuple(rng.integers(-512,513,size=shape)/1024 for _ in range(4)))]:
            actual=solve(exe,n,t,arr)
            expected=literal(n,t,arr)
            for a,v in zip(actual,expected):
                assert all(a[k]==v[k] for k in v),(n,t,mode,a,v)
            checks.append(dict(n=n,t=t,mode=mode,sizes=len(actual),
                               splits=sum(a["splits"] for a in actual),joint=sum(a["both"] for a in actual),
                               retained=sum(a["retained"] for a in actual)))
            print(n,t,mode,"ok",flush=True)
    return checks



def borderline(exe):
    # All near-threshold signs forced into the exact signed accumulator.
    from fractions import Fraction
    result=[]
    f=TOL
    below=np.nextafter(f,0.)
    above=np.nextafter(f,1.)
    n,t=10,5
    r=comb(n,2)
    cases=[("equal",f,0.),("below",below,0.),("above",above,0.),
           ("cancel",.25,.25-f),("subnormal",f,-np.nextafter(0.,1.)),
           ("subnormal_loss",f,np.nextafter(0.,1.))]
    for mode,a,b in cases:
        d=Fraction(float(a))-Fraction(float(b))-Fraction(float(f))
        A=np.full((r,r),a)
        B=np.full((r,r),b)
        counts=solve(exe,n,t,(A,A,B,B))
        for s in counts:
            assert s["near_edge"]==s["near_ring"]==s["splits"]
            win=s["splits"] if d>0 else 0
            assert s["both"]==s["edge"]==s["ring"]==win
            assert s["retained"]==(s["trials"] if d>0 else 0)
        result.append(dict(n=n,t=t,mode=mode,sizes=len(counts),
                           splits=sum(u["splits"] for u in counts),joint=sum(u["both"] for u in counts),
                           retained=sum(u["retained"] for u in counts)))
    return result


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    save(Path(sys.argv[2]),"controls",controls(sys.argv[1])+borderline(sys.argv[1]))
