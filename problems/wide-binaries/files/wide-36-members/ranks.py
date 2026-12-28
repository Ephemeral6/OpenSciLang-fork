"""Exhaust the possible ordered 36-vs-36 contrasts sharing 32 of the same 40.

Use exact integers after clearing denominators. Count disjoint pairs by
inclusion-exclusion, checking against direct enumeration on small fixtures.
These ranks are descriptive. No random assignment is assumed.
"""
from bisect import bisect_left,bisect_right
from itertools import combinations
from collections import defaultdict
from math import comb,lcm
from pathlib import Path
import sys

from member_data import ARCH,OTHER,catalog,ordered,write
from measure import score,groups


def subsets(a):
    for n in range(5):
        for c in combinations(a,n):
            yield c,(-1)**n


def disjoint(q,t):
    # For any held-out set A the eligible opponents B are four-subsets
    # containing none of A. Counting subset intersections enforces disjointness.
    assert t>=0
    total=ties=above=0
    values={a:sum(q[i] for i in a) for a in combinations(sorted(q),4)}
    index=defaultdict(list)
    for b,v in sorted(values.items(),key=lambda r:r[1]):
        for sub,_ in subsets(b):
            index[sub].append(v)
    for a,u in values.items():
        limit=u-t
        for subset,sign in subsets(a):
            ordered_scores=index[subset]
            start=bisect_left(ordered_scores,limit)
            end=bisect_right(ordered_scores,limit)
            total+=sign*len(ordered_scores)
            above+=sign*end
            ties+=sign*(end-start)
    assert total==comb(len(q),4)*comb(len(q)-4,4)
    return total,above,ties,index[()]


def check(q,t):
    n,up,tie,_=disjoint(q,t)
    choices=[(set(a),sum(q[i] for i in a)) for a in combinations(sorted(q),4)]
    ds=[u-v for a,u in choices for b,v in choices if a.isdisjoint(b)]
    assert (n,up,tie)==(len(ds),sum(v>=t for v in ds),ds.count(t))
    return n,up,tie


def main(root,dest):
    assert check({i:1 for i in range(10)},0)==(3150,3150,3150)
    assert check({i:1 for i in range(12)},1)==(34650,0,0)
    check({i:i*i%29 for i in range(12)},7)
    counts=[]
    for tag,name in [("corrected",ARCH),("other",OTHER)]:
        source=catalog(root,name)
        g=groups(ordered(dest/"membership.csv",source))
        rare=g["st_only"]+g["v5_only"]
        v={i:score(row)["x"] for i,row in enumerate(source.values(),1) if i in g["union40"]}
        denom=lcm(*(x.denominator for x in v.values()))
        q={i:int(x*denom) for i,x in v.items()}
        assert all(q[i]==x*denom for i,x in v.items())
        def selection(ids):
            return sum(q[i] for i in ids)
        t=selection(g["st"])-selection(g["v5"])
        assert t==selection(g["st_only"])-selection(g["v5_only"]) and t>0
        nc,upc,tiec=check({i:q[i] for i in rare},t)
        n,up,tie,sums=disjoint(q,t)
        assert nc==70 and n==91390*58905
        # The remaining 36 have a large mean exactly when the omitted sum is small.
        allsum=selection(g["union40"])
        ranks=[bisect_right(sums,allsum-selection(g[s])) for s in ["st","v2","v5"]]
        row=[tag,t/(36*denom),nc,upc,tiec,n,up,tie,up/n,2*up/n,len(sums),*ranks]
        print(*row)
        counts.append(row)
    write(dest/"ranks.csv","input difference fixed_common fixed_at_least fixed_ties full full_at_least "
          "full_ties fraction absolute_fraction subsets st_at_least v2_at_least v5_at_least",counts)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
