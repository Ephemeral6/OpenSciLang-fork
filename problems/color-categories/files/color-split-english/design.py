"""Expected empirical total variation with independent sampling at each end.

The input is the public processed OSF file. Intermediate user and vocabulary
records stay in memory. No IDs of people or terms are written to output.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import comb
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-repeat-pairing"))
from source import load,save,GROUPS


def geometric(chips):
    keys=sorted(chips,key=int)
    X=np.array([[float(chips[c]["CAM16_"+key+"_UCS"]) for key in "Jab"] for c in keys])
    assert np.all(np.isfinite(X)) and X.shape==(600,3)
    d=np.linalg.norm(X[:,None]-X[None,:],axis=2)
    rank=np.argsort(np.argsort(d,axis=1,kind="stable"),axis=1,kind="stable")
    assert rank.diagonal().max()==0
    return keys,X,d,rank


def prepared(src):
    chips,bygroup,total=load(src)
    keys,X,d,rank=geometric(chips)
    data=[]
    info=[]
    for g in GROUPS:
        series=[{u:tuple(k for k,tm in z) for u,z in bygroup[g][c].items()} for c in keys]
        data.append(series)
        info.append(dict(group=g,rows=total[g],ids=len(set().union(*series)),chips=len(keys),
                         id_cells=sum(map(len,series)),min_ids=min(map(len,series)),
                         max_ids=max(map(len,series)),at_least10=sum(len(x)>=10 for x in series)))
    return data,info,keys,X,d,rank


def admitted(data,limit):
    return np.array([min(len(g[i]) for g in data)>=limit for i in range(len(data[0]))])


def edges(rank,mask,k,mutual=False):
    r=(np.maximum if mutual else np.minimum)(rank,rank.T)
    return np.triu_indices_from(r,1) if k>=len(mask) and mask.all() else np.nonzero(
        np.triu(mask[:,None]&mask[None,:]&(r<=k),1))


@lru_cache(None)
def survival(N,k,full,parts):
    """For one term, full IDs always use it, fractional IDs are Bernoulli."""
    assert N>=k and N>=full+len(parts) and full+len(parts)>0
    q=[F(1)]
    for p in parts:
        assert 0<p<1
        q=[a*(1-p)+b*p for a,b in zip(q+[0],[0]+q)]
    mass=[F(0)]*(k+1)
    for i,value in enumerate(q):
        n=full+i
        for j in range(max(0,k+n-N),min(k,n)+1):
            mass[j]+=value*F(comb(n,j)*comb(N-n,k-j),comb(N,k))
    assert sum(mass)==1
    exact=tuple(sum(mass[i:]) for i in range(1,k+1))
    assert sum(exact)==F(k,N)*(full+sum(parts))
    return exact


def stimulus(records,k,raw=False):
    N=len(records)
    full=Counter()
    frac=defaultdict(list)
    if raw:
        full.update(v for seq in records.values() for v in seq)
        N=sum(full.values())
    else:
        for ans in records.values():
            for t,n in Counter(ans).items():
                if n==len(ans):
                    full[t]+=1
                else:
                    frac[t].append(F(n,len(ans)))
    out={}
    for t in sorted(full.keys()|frac.keys()):
        if k==0:
            out[t]=float(F(full[t]+sum(frac[t]),N))
        else:
            out[t]=np.array(survival(N,k,full[t],tuple(sorted(frac[t]))),float)
    return out


def distances(series,ij,k,raw=False):
    ii,jj=ij
    covered=set(ii)|set(jj)
    cells={i:stimulus(series[i],k,raw) for i in covered}
    vals=[]
    for x,y in zip(ii,jj):
        a,b=cells[x],cells[y]
        if len(a)>len(b):
            a,b=b,a
        if k==0:
            val=1-sum(min(v,b.get(t,0)) for t,v in a.items())
        else:
            val=1-sum(float(np.dot(v,b[t])) for t,v in a.items() if t in b)/k
        vals.append(val)
    D=np.array(vals)
    assert D.min()>=-1e-12 and D.max()<=1+1.e-12
    return D.clip(0,1)


def small_distribution(series,k):
    selections=[]
    for ids in combinations(series,k):
        wt=F(1,comb(len(series),k))
        for i in ids:
            wt/=len(series[i])
        selections.extend((Counter(seq),wt) for seq in product(*(series[i] for i in ids)))
    return selections


def tests():
    a={1:"AA",2:"AB",3:"ABG",4:"G"}
    b={1:"GG",5:"B",6:"AAA",7:"RBG",8:"BG"}
    edge=([0],[1])
    for n in range(1,5):
        direct=sum(u*v*(1-F(sum((x&y).values()),n))
                   for x,u in small_distribution(a,n) for y,v in small_distribution(b,n))
        assert abs(float(direct)-distances([a,b],edge,n)[0])<1e-13
    # A two-ID balanced population: D_1 is nonzero despite identical populations.
    z={0:"R",1:"B"}
    assert distances([z,z],edge,0)[0]==0
    assert distances([z,z],edge,1)[0]==.5
    assert distances([z,z],edge,2)[0]==0
    assert distances([{1:"B"},{2:"G"}],edge,1)[0]==1
