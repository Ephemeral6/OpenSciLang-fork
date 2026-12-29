"""Within-ID and pooled couplings for repeated colours, exact arithmetic.
No individual data are written to any file.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"color-repeat-pairing"))
from source import load,save


def probs(items):
    return {k:F(n,len(items)) for k,n in Counter(items).items()}


def mismatch(p,q):
    return 1-sum((v*q.get(k,0) for k,v in p.items()), F(0))


def tv(p,q):
    return 1-sum((min(v,q.get(k,0)) for k,v in p.items()), F(0))


def pooled(rows,weights):
    out=defaultdict(F)
    for r,w in zip(rows,weights):
        for k,v in r.items():
            out[k]+=w*v
    assert sum(out.values())==1
    return dict(out)


def poisson(ps):
    counts=[F(1)]
    for p in ps:
        counts=[a*(1-p)+b*p for a,b in zip(counts+[F(0)],[F(0)]+counts)]
    return counts


def random_one(A,B):
    """Expected TV if we draw just one released answer for each ID and end."""
    gap=F(0)
    for k in set().union(*A,*B):
        p=poisson([r.get(k,0) for r in A])
        q=poisson([r.get(k,0) for r in B])
        gap+=sum(abs(i-j)*s*t for i,s in enumerate(p) for j,t in enumerate(q))
    return gap/(2*len(A))


def measure(data,edge,shared,weights=None,one=False):
    l,r=edge
    n=len(shared)
    assert n>=2
    if weights is None:
        weights=[F(1,n)]*n
    A=[probs(data[l][u]) for u in shared]
    B=[probs(data[r][u]) for u in shared]
    D=tv(pooled(A,weights),pooled(B,weights))
    R=sum(w*mismatch(a,b) for w,a,b in zip(weights,A,B))
    V=sum(w*tv(a,b) for w,a,b in zip(weights,A,B))
    W=F(0)
    for names,col in ((A,l),(B,r)):
        for u,p,w in zip(shared,names,weights):
            m=len(data[col][u])
            W+=w*mismatch(p,p)*F(m,2*(m-1))
    T=random_one(A,B) if one else F(0)
    assert D<=V<=R and 0<=R-V<=W
    if one:
        assert D<=T<=R
    return dict(R=R,F=V,D=D,W=W,T=T,within=R-V,across=V-D,total=R-D)


def read(path):
    chips,cells,totals=load(path)
    keys=sorted(chips,key=int)
    coords=np.array([[float(chips[c]["CAM16_"+k+"_UCS"]) for k in "Jab"] for c in keys])
    assert len(keys)==600 and np.isfinite(coords).all()
    distance=np.linalg.norm(coords[:,None,:]-coords[None,:,:],axis=-1)
    rank=np.argsort(np.argsort(distance,axis=1,kind="stable"),axis=1,kind="stable")
    assert np.all(rank.diagonal()==0)
    allcells={}
    report=[]
    for label,rows in cells.items():
        d={i:{u:tuple(t for t,v in obs) for u,obs in rows[k].items() if len(obs)>=2}
           for i,k in enumerate(keys)}
        count=Counter(u for v in d.values() for u in v)
        report.append(dict(sample=label,all_rows=totals[label],
                           repeat_cells=sum(count.values()),repeat_ids=len(count),
                           multiple_colours=sum(n>1 for n in count.values())))
        allcells[label]=d
    return keys,coords,distance,rank,allcells["French"],report


def connections(data,rank,k,mutual=False,exact=False,drop=None):
    use=[{u for u,v in data[i].items() if (not exact or len(v)==2) and u!=drop}
         for i in range(len(data))]
    condition=np.maximum if mutual else np.minimum
    ii,jj=np.nonzero(np.triu(condition(rank,rank.T)<=k,k=1))
    pairs={}
    for i,j in zip(ii,jj):
        users=use[i]&use[j]
        if len(users)>=2:
            pairs[int(i),int(j)]=sorted(users)
    return pairs


def combine(data,rank,distance,name,k,mutual=False,exact=False,by_id=False,
            exclude=None,except_chip=None,one=False):
    pairs=connections(data,rank,k,mutual,exact,exclude)
    if except_chip is not None:
        pairs={e:v for e,v in pairs.items() if except_chip not in e}
    freq=Counter(u for ids in pairs.values() for u in ids)
    results={}
    agg=defaultdict(F)
    for e,ids in pairs.items():
        if by_id:
            assert not one
            ww=[F(1,len(freq)*freq[u]) for u in ids]
        else:
            ww=[F(1,len(pairs)*len(ids))]*len(ids)
        total=sum(ww)
        values=measure(data,e,ids,[v/total for v in ww],one)
        results[e]=values
        for key,x in values.items():
            agg[key]+=x*total
    assert agg["total"]>0
    ends={(i,u) for e,ids in pairs.items() for i in e for u in ids}
    obs=sum(len(data[i][u]) for i,u in ends)
    positive=sum(s["total"]>0 for s in results.values())
    pooled=agg["within"]/agg["total"]
    summary=dict(mode=name,k=k,edges=len(pairs),colours=len(set(i for i,u in ends)),
                 ids=len(freq),edges_by_id=sum(freq.values()),cells=len(ends),rows=obs,
                 max_edges_id=max(freq.values()),min_distance=min(distance[e] for e in pairs),
                 max_distance=max(distance[e] for e in pairs),max_shared=max(map(len,pairs.values())),
                 total_positive=positive,within_positive=sum(s["within"]>0 for s in results.values()),
                 across_positive=sum(s["across"]>0 for s in results.values()),
                 above_half=sum(s["within"]>s["across"] for s in results.values()),
                 below_half=sum(s["within"]<s["across"] for s in results.values()),
                 R=float(agg["R"]),F=float(agg["F"]),D=float(agg["D"]),W=float(agg["W"]),
                 T=float(agg["T"]) if one else "",within=float(agg["within"]),
                 across=float(agg["across"]),total=float(agg["total"]),
                 fraction=float(pooled),fraction_exact=str(pooled))
    return summary,agg,pairs,results


def checks():
    def case(a,b):
        return measure({0:dict(enumerate(a)),1:dict(enumerate(b))},(0,1),[0,1],one=True)
    stable=case(("BB","GG"),("BB","GG"))
    swap=case(("BB","GG"),("GG","BB"))
    mixed=case(("BG","BG"),("BG","BG"))
    assert stable["D"]==swap["D"]==0 and stable["R"]==0 and swap["R"]==1
    assert swap["within"]==0 and swap["across"]==1
    assert mixed["within"]==F(1,2) and mixed["across"]==0
    assert mixed["W"]==1 and mixed["T"]==F(3,8)
    p=["RBG","BB","RGG"]
    q=["BG","RRG","GG"]
    score=random_one(list(map(probs,p)),list(map(probs,q)))
    direct=[tv(probs(a),probs(b)) for a in product(*p) for b in product(*q)]
    assert score==sum(direct)/len(direct)


if __name__=="__main__":
    checks()
