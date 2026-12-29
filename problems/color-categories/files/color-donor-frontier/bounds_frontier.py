"""Post hoc finite-table bound at the minimum number of regressions.

For each possible smallest losing set, certify an upper bound by adding
nonnegative multiples of the retained-language gains to the objective.
All certificate tests and feasible weights use rational arithmetic.
"""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
from cone import add,scale,dot,det,average,gain,apply,weights
from audit import constraints,read
from inputs import save


def covers(terms,limit):
    @lru_cache(None)
    def walk(rows,k):
        if not rows:
            assert k==0
            return frozenset([0])
        if k==0:
            return frozenset()
        candidates=set()
        a=rows[0]
        while a:
            bit=a&-a
            a^=bit
            new=tuple(t for t in rows if not t&bit)
            candidates.update(bit|x for x in walk(new,k-1))
        return frozenset(candidates)
    return sorted(walk(terms,limit))


def inverse(H,x):
    a,b,c=H
    D=a*c-b*b
    return (c*x[0]-b*x[1])/D,(a*x[1]-b*x[0])/D


def upper(H,mu,V,mults):
    r=mu
    k=F(1)
    for i,t in mults.items():
        assert t>=0
        r=add(r,scale(t,V[i]))
        k+=t
    d=scale(1/k,inverse(H,r))
    return dot(r,d),d


def miss(x,y):
    return add(x,scale(-1,y))


def candidates(H,mean,V,keep):
    # Search certificates supported by two retained languages.
    # No claim that such a certificate always exists. All six are checked.
    for i,j in combinations(keep,2):
        v,w=V[i],V[j]
        u=miss(v,w)
        r=(u[1],-u[0])
        if not any(r):
            continue
        # Common boundary of the two quadratic constraints.
        d=scale(2*dot(v,r)/dot(r,apply(H,r)),r)
        h=apply(H,d)
        a,b,c=miss(v,h),miss(w,h),miss(h,mean)
        den=det(a,b)
        if den:
            l,rho=det(c,b)/den,det(a,c)/den
            if min(l,rho)>=0:
                yield {i:l,j:rho}


def bound(H,V,keep):
    m=average(V)
    best=None
    for mult in candidates(H,m,V,keep):
        u,d=upper(H,m,V,mult)
        if best is None or u<best[0]:
            best=(u,d,mult)
    hi,d,mult=best
    q=dot(d,apply(H,d))
    assert min(weights(d))>=0 and all(gain(H,V[i],d)>=0 for i in keep)
    lo=gain(H,m,d)
    assert 0<lo==hi and q>0
    return lo,hi,mult,d


def run(out):
    rows=read(out,"languages")
    proof=[]
    frontier=[]
    for desc in read(out,"regions"):
        if desc["domain"]!="all":
            continue
        g=desc["region"]
        part=[r for r in rows if r["domain"]=="all" and r["region"]==g]
        H=tuple(F(desc[k]) for k in ("h11","h12","h22"))
        V=[(F(t["v1"]),F(t["v2"])) for t in part]
        minimum=int(desc["min_worse"])
        sets=covers(constraints(V),minimum)
        print("sets",g,len(sets),flush=True)
        best=None
        ceiling=F(0)
        for mask in sets:
            def ids(mask):
                return [i for i in range(len(part)) if mask&(1<<i)]
            def codes(index):
                return "/".join(part[i]["code"] for i in index)
            assert len(ids(mask))==minimum
            keep=ids(~mask)
            lo,hi,mult,d=bound(H,V,keep)
            assert sum(gain(H,v,d)<0 for v in V)==minimum
            cert=dict(region=g,excluded=codes(ids(mask)),active=codes(mult),
                      multipliers="|".join(str(t) for t in mult.values()),
                      upper=str(hi),lower=str(lo),x=str(d[0]),y=str(d[1]))
            proof.append(cert)
            ceiling=max(hi,ceiling)
            if best is None or lo>best[0]:
                best=lo,cert,d,mask
        lo,cert,d,mask=best
        w=weights(d)
        print("best",g,float(lo)*1e6,float(ceiling)*1e6,
              "gap",float(ceiling-lo),"weights",list(map(float,w)),cert["excluded"],flush=True)
        assert ceiling==lo
        frontier.append(dict(region=g,n=len(V),minimum=minimum,sets=len(sets),
                             excluded=cert["excluded"],gain=float(lo),bound=float(ceiling),
                             gap=float(ceiling-lo),first=str(w[0]),second=str(w[1]),third=str(w[2]),
                             w1=float(w[0]),w2=float(w[1]),w3=float(w[2]),
                             worst=float(min(gain(H,v,d) for v in V)),
                             better=sum(gain(H,v,d)>0 for v in V)))
    save(out,"bounds",proof)
    save(out,"frontier",frontier)


if __name__=="__main__":
    run(Path(sys.argv[1]))
