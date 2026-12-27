"""Recompute the two fixed visual comparators without using any sampled donor."""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import csv

from expectation import BASE,PLACES,load,save
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.distance import cdist
from dataset import sectors
from models import ridge

GROUPS=list(PLACES)
EPS=1e-12


def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def rbf(x,y,splits):
    pred=np.full_like(y,np.nan)
    for train,test in splits:
        sd=x[train].std(axis=0)
        sd[sd<1e-12]=np.inf
        z=(x-x[train].mean(axis=0))/sd
        k=np.exp(-cdist(z,z[train],"sqeuclidean")/(18*.5**2))
        k-=k[train].mean(axis=0)
        k-=k.mean(axis=1,keepdims=True)
        mean=y[train].mean()
        a=cho_solve(cho_factor(k[train]+np.eye(len(train))),y[train]-mean)
        pred[test]=mean+k[test] @ a
    assert np.isfinite(pred).all()
    return np.clip(pred,0,1)


def references(data):
    # Rows are indexed by (language number, source group).
    published={(r["target"],r["source"]):float(r["visual"])
               for r in read(BASE/"color-region-holdout"/"routes.csv")}
    kernels={(r["target"],r["source"]):float(r["mae"])
             for r in read(BASE/"color-region-holdout"/"alternative_routes.csv")
             if r["rule"]=="rbf_0.5"}
    results={}
    splits=list(sectors())
    for target,source in permutations(GROUPS,2):
        take=(data.areas!=target)&(data.areas!=source)
        fit=data.d10[take].mean(axis=0)
        a=ridge(data.x,fit,splits)
        b=rbf(data.x,fit,splits)
        ixs=np.flatnonzero(data.areas==target)
        err=abs(data.d10[ixs]-a)
        kerr=abs(data.d10[ixs]-b)
        assert abs(err.mean()-published[target,source])<EPS
        assert abs(kerr.mean()-kernels[target,source])<EPS
        for j,index in enumerate(ixs):
            results[data.people[index][0],source]=(err[j].mean(),kerr[j].mean(),(err[j]**2).mean())
    assert len(results)==237
    return results


def expectations(path):
    rows=read(path/"expectations.csv")
    d={(int(r["language"]),r["source"],int(r["k"])):
       Fraction(int(r["numerator"]),int(r["denominator"])) for r in rows}
    assert len(d)==len(rows)==4588
    return d
