"""Post hoc diagnostic. Permute target edge scores within fixed blocks.
This exercise preserves their marginal distribution but not shared endpoints.
"""
import csv
from itertools import permutations
from pathlib import Path
import sys

import numpy as np
from design import save


def evaluate(P,t):
    err=np.abs(P[:,None,:]-t[None,:,None])
    g=err[:,:,:2].mean(axis=2)
    s=err[:,:,2:].mean(axis=2)
    return np.stack([g,s,g-s],axis=0)


def exchange(mat):
    # Mean and variance of a random permutation sum, for a fixed matrix.
    n=mat.shape[-1]
    mean=mat.mean(axis=(1,2))
    centered=mat-mat.mean(axis=1,keepdims=True)-mat.mean(axis=2,keepdims=True)+mean[:,None,None]
    var=(centered**2).sum(axis=(1,2))/(n-1) if n>1 else np.zeros_like(mean)
    return n*mean,var


def control():
    v=np.array([[.02,.2,.5,.7],[.7,.4,.2,.3],[.4,.3,.6,.9],[.7,.2,.8,.7]])
    a=np.stack([v,v.T,np.ones_like(v)])
    ref=np.array([a[:,np.arange(4),list(p)].sum(axis=1) for p in permutations(range(4))])
    mu,var=exchange(a)
    np.testing.assert_allclose(mu,ref.mean(axis=0),rtol=0,atol=1e-13)
    np.testing.assert_allclose(var,ref.var(axis=0),rtol=0,atol=1e-13)


def run(out):
    control()
    with (out/"edges.csv").open(encoding="utf8") as h:
        records=list(csv.DictReader(h))
    def col(key):
        return np.array([float(r[key]) for r in records])
    n=len(records)
    P=np.column_stack([(col(k[0])+col(k[1]))/2 for k in ("AB","CD","AC","BD","AD","BC")])
    tgt=col("H")
    results=[]
    for cuts in (1,2,4,8):
        label=np.zeros(n,dtype=int)
        for axis in ("lightness","distance"):
            idx=np.argsort(col(axis),kind="stable")
            label=label*cuts
            for j,ix in enumerate(np.array_split(idx,cuts)):
                label[ix]+=j
        observed=np.zeros(3)
        mu=np.zeros(3)
        var=np.zeros(3)
        for label_id in np.unique(label):
            use=label==label_id
            mat=evaluate(P[use],tgt[use])
            m,v=exchange(mat)
            observed+=np.trace(mat,axis1=1,axis2=2)
            mu+=m
            var+=v
        sd=np.sqrt(var)/n
        for idx,key in enumerate(("grouped","split","gain")):
            results.append(dict(marginal_bands=cuts,blocks=len(np.unique(label)),stat=key,
                                actual=observed[idx]/n,reference=mu[idx]/n,sd=sd[idx],
                                difference=(observed[idx]-mu[idx])/n))
        print(cuts,len(np.unique(label)),np.round(mu/n,7),np.round((observed-mu)/n,7),
              np.round(sd,7),flush=True)
    save(out,"permutation",results)


if __name__=="__main__":
    run(Path(sys.argv[1]))
