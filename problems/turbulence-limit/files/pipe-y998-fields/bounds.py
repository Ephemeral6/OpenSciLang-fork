"""Exact inequalities on the decimal entries of moments.csv.

A generalized eigenproblem supplies candidate vectors only. The final
inequalities use rational arithmetic, including the products of means.
"""
import csv
from fractions import Fraction as F
from itertools import product, permutations
from pathlib import Path
import sys

import numpy as np

from moments import save

FIELDS = "ur ut uz rr tt zz rt rz tz".split()


def block(row, r=1, t=1, recipe="as_is", factor=F(1), mean=True):
    x,y,z,a,b,c,d,e,f = [F(row[k]) for k in FIELDS]
    if recipe=="swap":
        d,f = f,d
    if recipe=="drop":
        d = F(0)
    sig = [r,t,1]
    m = [(x,y,z)[i]*sig[i]*factor for i in range(3)]
    c0 = [[a,d,e],[d,b,f],[e,f,c]]
    cov = [[c0[i][j]*sig[i]*sig[j]*factor**2 for j in range(3)] for i in range(3)]
    if not mean:
        return cov
    return [[cov[i][j]+m[i]*m[j] for j in range(3)]+[m[i]]
            for i in range(3)]+[m+[F(1)]]


def det(a):
    k = len(a)
    val = F(0)
    for p in permutations(range(k)):
        inversions = sum(p[i]>p[j] for i in range(k) for j in range(i+1,k))
        w = F((-1)**inversions)
        for j in range(k):
            w *= a[j][p[j]]
        val += w
    return val


def combine(weights, mats):
    k = len(mats[0])
    assert len(weights)==len(mats)
    return [[sum(w*M[i][j] for w,M in zip(weights,mats)) for j in range(k)] for i in range(k)]


def minors(A, B, mass):
    mat = combine([1,-mass], [A,B])
    return [det([r[:j] for r in mat[:j]]) for j in range(1,len(A)+1)]


def quad(A, v):
    return sum(x*y*a for x,row in zip(v,A) for y,a in zip(v,row))


def vector(A, B):
    """Get a candidate separator from B, then round its components."""
    L = np.linalg.inv(np.linalg.cholesky(np.asarray(B,dtype=float)))
    mat = L @ np.asarray(A,dtype=float) @ L.T
    values, basis = np.linalg.eigh(mat)
    x = L.T @ basis[:,0]
    z = x/np.max(abs(x))
    if z[np.argmax(abs(z))] < 0:
        z *= -1
    return values[0], [int(round(f*10**8)) for f in z]


def brackets(A, Bs):
    """Give a lower bound by a single frame, an upper bound for any mix."""
    q, v = vector(A, Bs[0])
    denom = [quad(b,v) for b in Bs]
    assert min(denom)>0
    scale = 10**6
    low = F(int(q*scale),scale)
    # Rational test of a feasible residual at the first frame.
    assert 0 < low < 1 and all(m>0 for m in minors(A,Bs[0],low))
    # Exact upper bound from the same vector applied to all frames.
    ratio = quad(A,v)/min(denom)
    high = low+F(1,scale)
    assert low <= ratio < high
    return low,high,v,minors(A,Bs[0],low),ratio,denom


def verify(folder):
    with (folder/"moments.csv").open(encoding="utf8") as f:
        rows = [x for x in csv.DictReader(f) if x["Reb"]=="37700"]
    p, = [r for r in rows if r["group"]=="profile"]
    obs = [r for r in rows if r["group"].endswith(".h5")]
    assert [r["group"] for r in obs]==[f"fields_{i:08d}.h5" for i in (0,160000,320000)]
    outputs = []
    for factor in (F(1), F(999,1000), F(1001,1000)):
        for use_mean in (True,False):
            Bs = [block(r, factor=factor, mean=use_mean) for r in obs]
            avg = combine([F(1,3)]*3,Bs)
            for r,t in product((-1,1),repeat=2):
                A = block(p,r,t,"swap",mean=use_mean)
                lo,hi,v,d,bnd,projections = brackets(A,Bs)
                uniform = vector(A,avg)[0]
                outputs.append(dict(mean=int(use_mean), multiplier=float(factor),
                                    sign_r=r, sign_t=t, lower=float(lo), upper=float(hi),
                                    bound_decimal=float(bnd), equal_weight_eig=uniform,
                                    vector=" ".join(str(x) for x in v),
                                    residual_minors=" ".join(f"{float(x):.10g}" for x in d),
                                    projected_ratios=" ".join(f"{float(x/projections[0]):.12g}"
                                                              for x in projections)))
            if use_mean and factor==1:
                A = block(p,-1,1,"drop")
                claim = F(9842,10000)
                assert all(m>0 for m in minors(A,avg,claim))
                assert any(m<0 for m in minors(A,avg,claim+F(1,10000)))
                print("zero rt, equal weights", [float(x) for x in minors(A,avg,claim)])
    save(folder,"bounds",outputs)


def pooled_controls(folder):
    with (folder/"moments.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    out = []
    for re in sorted({r["Reb"] for r in rows},key=int):
        p, = [r for r in rows if r["Reb"]==re and r["group"]=="profile"]
        obs = [r for r in rows if r["Reb"]==re and r["group"].endswith(".h5")]
        B = combine([F(1,len(obs))]*len(obs), list(map(block,obs)))
        for recipe in ("as_is","swap","drop"):
            for sr,st in product((-1,1),repeat=2):
                A = block(p,sr,st,recipe)
                if min(minors(A,B,F(0)))<=0:
                    msg = "nonpositive target"
                    lo,hi = "", ""
                else:
                    # Locate a 1e-6 bracket on the equal-weight limit using
                    # strictly positive leading minors, then verify it exactly.
                    val,v = vector(A,B)
                    q = F(int(val*10**6),10**6)
                    assert 0<q<1 and min(minors(A,B,q))>0
                    assert min(minors(A,B,q+F(1,10**6))) < 0
                    msg = "bracketed"
                    lo,hi = float(q), float(q+F(1,10**6))
                out.append(dict(Reb=re, recipe=recipe, sign_r=sr, sign_t=st,
                                status=msg, lower=lo, upper=hi))
    save(folder,"equal_weights",out)


def controls():
    # Known two-dimensional variance problem with an exact 1/3 optimum.
    A = [[F(2),F(0)],[F(0),F(1)]]
    B = [[F(2),F(0)],[F(0),F(3)]]
    C = [[F(1),F(1)],[F(1),F(4)]]
    lo,hi,v,d,bnd,q = brackets(A,[B,C])
    assert lo < F(1,3) < hi and bnd==F(1,3)
    assert det(B)==6 and det(C)==3 and det(A)==2
    assert min(minors(A,B,F(2,5)))<0


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    controls()
    verify(Path(sys.argv[1]))
    pooled_controls(Path(sys.argv[1]))
