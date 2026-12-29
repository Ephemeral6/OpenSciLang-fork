"""Exact conditional pairing distributions by integer counting."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate
from math import comb, lcm, prod


def disagreement(counts):
    return comb(sum(counts),2)-sum(comb(n,2) for n in counts)


def ways(n):
    return prod(range(1,2*n,2))


@lru_cache(None)
def histogram(counts):
    """Index = number of unequal pairs. The stubs are distinguishable."""
    if not counts:
        return (1,)
    n=sum(counts)//2
    assert sum(counts)==2*n
    answer=[0]*(n+1)
    remaining=list(counts)
    remaining[0]-=1
    # Fix one stub. Partner choice in class j has exactly remaining[j] ways.
    for j,choices in enumerate(remaining):
        if not choices:
            continue
        tail=remaining.copy()
        tail[j]-=1
        d=histogram(tuple(sorted((t for t in tail if t),reverse=True)))
        for w,u in enumerate(d):
            answer[w+int(j!=0)]+=choices*u
    assert sum(answer)==ways(n)
    assert sum(k*a for k,a in enumerate(answer))*(2*n-1)==ways(n)*disagreement(counts)
    return tuple(answer)


def product_poly(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:
                    out[i+j]+=x*y
    return out


def pile(groups,weights,keys,limit):
    # Drop states that cannot possibly be in the requested lower tail.
    ans={0:1}
    for n in keys:
        source=groups[n]
        lower=next(k for k,v in enumerate(source) if v)
        parts=[((k-lower)*weights[n],v) for k,v in enumerate(source) if v]
        new=Counter()
        for a,x in ans.items():
            for b,y in parts:
                if a+b<=limit:
                    new[a+b]+=x*y
        ans=dict(new)
    return ans


def tails(data):
    """data has one (n,w,K,counts) per chip, using exactly 2 rows per ID."""
    groups={}
    ws=Counter()
    denom=1
    for n,w,K,counts in data:
        assert K==disagreement(counts) and n>=2
        d=histogram(counts)
        assert d[w]>0
        groups[n]=product_poly(groups.get(n,[1]),d)
        ws[n]+=w
        denom*=ways(n)
    assert prod(sum(v) for v in groups.values())==denom
    # A secondary statistic is the unweighted number of unequal pairs.
    poly=[1]
    for h in groups.values():
        poly=product_poly(poly,h)
    count=sum(poly[:sum(ws.values())+1])
    # Primary: mean over chips of (between - within). For fixed counts it
    # decreases with a weighted sum of within-chip disagreement numbers.
    L=lcm(*(2*n*(n-1) for n in groups))
    weights={n:(2*n-1)*L//(2*n*(n-1)) for n in groups}
    limit=sum(weights[n]*(ws[n]-next(k for k,v in enumerate(d) if v))
              for n,d in groups.items())
    # Split to avoid a very large dense lattice for the larger sample.
    a=pile(groups,weights,sorted(set(groups)&{2,3,4,6}),limit)
    b=pile(groups,weights,sorted(set(groups)-{2,3,4,6}),limit)
    keys=sorted(b)
    partial=[0]+list(accumulate(b[k] for k in keys))
    equal=sum(v*partial[bisect_right(keys,limit-k)] for k,v in a.items())
    assert 0<equal<=denom and 0<count<=denom
    return F(equal,denom),F(count,denom),sum(ws.values()),L


def metrics(rows):
    names=[v[0] for pair in rows for v in pair]
    n=len(rows)
    counts=tuple(sorted(Counter(names).values(),reverse=True))
    K=disagreement(counts)
    w=sum(pair[0][0]!=pair[1][0] for pair in rows)
    assert n>=2
    return (n,w,K,counts),F(w,n),F(K-w,2*n*(n-1))


def brute(xs):
    if not xs:
        return [0]
    return [int(xs[0]!=xs[i])+n for i in range(1,len(xs))
            for n in brute(xs[1:i]+xs[i+1:])]


def controls():
    def toy(a,b):
        return [[(x,"a"),(y,"b")] for x,y in zip(a,b)]
    a=toy("BG","BG")
    b=toy("BG","GB")
    assert Counter(z[0] for p in a for z in p)==Counter(z[0] for p in b for z in p)
    assert metrics(a)[1:]==(0,1)
    assert metrics(b)[1:]==(1,F(1,2))
    assert metrics(toy("BB","BB"))[1:]==(0,0)
    h=[metrics(x)[0] for x in (a,b,toy("ABC","ABC"))]
    expected=F(sum(F(x+y)*F(3,4)+F(z)*F(5,12)<=F(3,2)
                   for x in brute("BBGG") for y in brute("BGGB") for z in brute("ABCABC")),135)
    assert tails(h)[0]==expected
    for labels in ("AAAA", "ABAB", "ABCD", "AAAABB","AAAABBCC","ABCDEABCDE"):
        c=Counter(brute(labels))
        h=histogram(tuple(sorted(Counter(labels).values(),reverse=True)))
        assert all(c[i]==n for i,n in enumerate(h))


if __name__=="__main__":
    controls()
