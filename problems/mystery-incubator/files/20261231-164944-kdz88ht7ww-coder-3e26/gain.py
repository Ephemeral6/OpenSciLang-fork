"""Garland et al. 2011 Fig. 1, PDF p. 2. Python 3.10+ with NumPy.
Columns west to east. Rows 1998 to 2008. '-' denotes unavailable data.
K S P D B C R L Y G H = black, grey, pink, dark blue, blue, light blue,
dark red, light red, yellow, dark green, light green. Annual sets ignore
within-year ordering. All fills are mathematical sensitivity checks only.
"""
from itertools import combinations, permutations
from fractions import Fraction as F
from collections import Counter
import numpy as np

GRID = """K K K - P P
K K K - - K
D K KS - - -
D D SD - KS KS
B B B - - -
R B B B B -
R BR - B B B
L R - R B BR
Y L L L L BR
G Y Y - YC CL
H G G - C C"""
TYPES = 'KSPDBCRLYGH'
X = [[frozenset(v) - {'-'} for v in row.split()] for row in GRID.splitlines()]
GAPS = [(t,i) for t,row in enumerate(X) for i,x in enumerate(row) if not x]
assert len(GAPS) == 15


def decompose(panel):
    # Split each cross-year Jaccard match into one term per shared type.
    scores = Counter()
    counts = Counter()
    n = 0
    for a,b in zip(panel,panel[1:]):
        for i,j in combinations(range(6),2):
            if not all((a[i],b[i],a[j],b[j])):
                continue
            n += 1
            for u,v,s in [(i,j,1),(j,i,-1)]:
                for x in a[u] & b[v]:
                    key = ('gain' if x not in a[v] else 'repeat',
                           'stay' if x in b[u] else 'loss', s)
                    scores[key] += F(1,len(a[u] | b[v]))
                    counts[key] += 1
    gain = sum(w*s for (k,_,s),w in scores.items() if k=='gain')
    total = sum(w*s for (_,_,s),w in scores.items())
    return n, gain/n, total/n, scores, counts


def verify(words, expected):
    panel = [r.copy() for r in X]
    for (t,i),v in zip(GAPS,words.split(),strict=True):
        assert set(v) <= set(TYPES) and v
        panel[t][i] = frozenset(v)
    n,gain,total,_,_ = decompose(panel)
    assert n == 150 and gain == expected
    print('gap sets',words,'gain',gain,'total',total)


def minimum(cap):
    """Eliminate one gap at a time, keeping the exact minimum for every
    assignment of the remaining variables in the incident terms.
    A directed term sees at most three gaps. With sets of size <=2,
    12 clears every denominator. Even 300 terms of magnitude 12 fit int16.
    """
    opts = [frozenset(q) for n in range(1,cap+1) for q in combinations(TYPES,n)]
    m = len(opts)
    factors = []
    for t in range(10):
        for i,j in permutations(range(6),2):
            args = [(t,i),(t,j),(t+1,j)]
            scope = tuple(sorted(set(args) & set(GAPS)))
            table = np.zeros((m,)*len(scope),dtype=np.int16)
            for ids in np.ndindex(table.shape):
                fill = dict(zip(scope,[opts[k] for k in ids]))
                a,b,c = [fill.get(q,X[q[0]][q[1]]) for q in args]
                table[ids] = (1 if i<j else -1)*len((a & c)-b)*(12//len(a | c))
            factors.append((scope,table))
    gaps = GAPS.copy()
    while gaps:
        def neighbors(x):
            return sorted(set().union(*(k for k,v in factors if x in k)) - {x})
        g = min(gaps,key=lambda x:len(neighbors(x)))
        gaps.remove(g)
        rem = tuple(neighbors(g))
        incident = [(k,v) for k,v in factors if g in k]
        factors = [(k,v) for k,v in factors if g not in k]
        # Broadcast by sorted variable order. Slice the largest table
        # along the eliminated axis to avoid a dense 66**5 array.
        best = np.full((m,)*len(rem),10000,dtype=np.int16)
        for n in range(m):
            tmp = sum(v.take(n,axis=k.index(g)).reshape(
                tuple(m if x in k else 1 for x in rem)) for k,v in incident)
            np.minimum(best,tmp,out=best)
        factors.append((rem,best))
    assert all(not k for k,v in factors)
    return F(sum(int(v) for k,v in factors),12*150)


if __name__ == '__main__':
    n,gain,total,scores,counts = decompose(X)
    assert (n,gain,total) == (64,F(33,128),F(25,64))
    print('matched pairs',n,'gain',gain,'total',total)
    for key in sorted(scores):
        print(key,'matches',counts[key],'weight',scores[key])
    for cap,expected,words in [
        (1,F(1,30),'S P D D D K B K B B B L B G C'),
        (2,F(1,300),'S P D D D KS B BK BR BR BR L B G CL')]:
        low = minimum(cap)
        print('cap',cap,'minimum',low)
        assert low == expected
        verify(words,low)
    print('size three counterexample only')
    verify('B P D D D KS B BKS BCR BCR BLR L B G CL',F(-1,1800))
