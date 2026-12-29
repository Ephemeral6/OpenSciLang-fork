"""Cross-check matching counts and sensitivity to the distinct-ID filter."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import sys

from source import load,save
from matching import histogram,tails
from analyze import select,avg


def brute_effect(users):
    names=[[p[0] for p in pair] for pair in users]
    n=len(names)
    w=sum(a!=b for a,b in names)
    between=sum(x!=y for i,a in enumerate(names) for b in names[:i] for x in a for y in b)
    freq=Counter(x for pair in names for x in pair)
    t=tuple(sorted(freq.values(),reverse=True))
    return (n,w,w+between,t),F(between,2*n*(n-1))-F(w,n)


@lru_cache(None)
def inverted(counts):
    """Count matchings with j marked same-label pairs, then unmark them."""
    n=sum(counts)//2
    terms=[1]
    for c in counts:
        tmp=[0]*(len(terms)+c//2)
        for j in range(c//2+1):
            weight=factorial(c)//(factorial(c-2*j)*2**j*factorial(j))
            for k,a in enumerate(terms):
                tmp[k+j]+=a*weight
        terms=tmp
    d=[0]*(n+1)
    for j,q in enumerate(terms):
        t=n-j
        marked=q*factorial(2*t)//(2**t*factorial(t))
        for k in range(j+1):
            d[n-k]+=marked*comb(j,k)*(-1)**(j-k)
    return tuple(d)


def run(path,out):
    chips,cells,tot=load(path)
    results=[]
    for lang,data in cells.items():
        people=Counter()
        vocab=defaultdict(set)
        for c,raw in data.items():
            for uid,pairs in raw.items():
                people[uid]+=len(pairs)
                for term,_ in pairs:
                    vocab[term].add(uid)
        assert min(map(len,vocab.values()))>=2
        chosen=select(data,people,"primary")
        if not chosen:
            continue
        other=defaultdict(set)
        for c,raw in data.items():
            for uid,pairs in raw.items():
                if uid not in chosen.get(c,{}):
                    for term,_ in pairs:
                        other[term].add(uid)
        for restrict in (False, True):
            stats=[]
            effects=[]
            keys=set()
            for c,g in chosen.items():
                if restrict and any(len(other[t])<2 for v in g.values() for t,_ in v):
                    continue
                item,val=brute_effect(list(g.values()))
                stats.append(item)
                effects.append(val)
                keys.update(g)
                n,w,K,h=item
                assert inverted(h)==histogram(h)
            assert len(stats)>=20
            p1,p2,obs,L=tails(stats)
            results.append(dict(sample=lang,require_external=int(restrict),ids=len(keys),
                                chips=len(stats),cells=sum(v[0] for v in stats),contrast=float(avg(effects)),
                                exact=str(avg(effects)),tail=float(p1),count_tail=float(p2)))
            print(lang,restrict,len(stats),len(keys),float(avg(effects)),float(p1),flush=True)
    print("checked count patterns",inverted.cache_info().currsize)
    save(out,"screen",results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
