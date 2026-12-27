"""Direct enumeration on real edges plus endpoint and second-moment checks."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import sys

import numpy as np
from numba import njit

from expectation import integer_maps, load
from subset_sums import totals
from reference import GROUPS,expectations,read


@njit
def traverse(x,y):
    # Change one membership bit at a time, visiting every subset exactly once.
    error=np.zeros(len(x)+1,dtype=np.int64)
    size=np.zeros(len(x)+1,dtype=np.int64)
    value=0
    k=0
    old=0
    for r in range(1,1<<len(x)):
        now=r^(r>>1)
        bit=old^now
        j=0
        while bit>1:
            bit>>=1
            j+=1
        step=1 if now>old else -1
        k+=step
        value+=step*x[j]
        error[k]+=abs(value-k*y)
        size[k]+=1
        old=now
    return size,error


def run(archive,lab,loc,out):
    data=load(archive,lab,loc)
    scale,maps=integer_maps(archive,data)
    expected=expectations(out)
    verified=0
    for g in GROUPS:
        source=maps[data.areas==g]
        n,edges=source.shape
        ids=np.flatnonzero(data.areas!=g)
        # Re-split the donors across halves and reverse the edge and target order.
        alt=np.concatenate((source[1::2],source[::2]))
        v=totals(alt[:,::-1],maps[ids[::-1],::-1],scale)
        for j,p in enumerate(ids[::-1]):
            num=data.people[p][0]
            for k in range(1,n+1):
                assert F(v[j,k-1],scale*k*edges*comb(n,k))==expected[num,g,k]
                verified+=1
        # Three test edges per area. Includes both orientations and the wrap.
        for e,p in zip((39,116,502),ids[:3]):
            counts,cost=traverse(source[:,e],maps[p,e])
            assert list(counts[1:])==[comb(n,k) for k in range(1,n+1)]
            exact=totals(source[:,e:e+1],maps[p:p+1,e:e+1],scale)
            assert np.array_equal(cost[1:],exact[0])
        # Leave out one and two maps, calculating remaining means by subtraction.
        total=source.sum(axis=0)
        for h in (1,2):
            k=n-h
            z=np.stack([total-source[list(q)].sum(axis=0) for q in combinations(range(n),h)])
            assert len(z)*edges*scale*k<2**63
            for p in ids:
                den=scale*k*edges*len(z)
                assert F(int(abs(z-k*maps[p]).sum()),den)==expected[data.people[p][0],g,k]
        # Independent explicit squared error over all 2-map samples.
        donors=data.d10[data.areas==g]
        y=data.d10[ids]
        direct=np.mean([np.mean((y-(u+v)/2)**2,axis=1) for u,v in combinations(donors,2)],axis=0)
        formula=np.mean((y-donors.mean(axis=0))**2,axis=1)+donors.var(axis=0).mean()*(n-2)/(2*(n-1))
        np.testing.assert_allclose(direct,formula,rtol=0,atol=1e-14)
    print("exact resplit checks",verified,"all direct edge, omission and MSE checks passed")
    rows=read(out/"subsets.csv")
    assert len(rows)==84 and not any(int(r["ties"]) for r in rows)
    for r in rows:
        p=[i for i,row in enumerate(data.people) if row[2]==r["target"]]
        cross=sum(expected[data.people[i][0],r["source"],int(r["k"])] for i in p)/len(p)
        assert abs(float(cross)-float(r["mae"]))<1e-12
    print("84 route checks passed")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
