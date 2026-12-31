"""Lower bounds for unrestricted gaps, scaled by D to keep integer arithmetic."""
from itertools import combinations, product
from fractions import Fraction as F
from fixed import E, O, V, X, opts
from functools import lru_cache
from math import lcm
D=lcm(*range(1,65))
N={i:[] for i in range(66)}
gg=[]
for i,j,s in E:
    if i in V and j in V:gg.append((i,j,s))
    else:
        N[i].append((j,s))
        N[j].append((i,s))

# Replace each two-gap term by a constant and optional singleton terms.
anchors={v:[] for v in V}
C=0
for (i,j,s),c in zip(gg,'---DddBbb--S',strict=True):
    if c=='-':C+=min(0,s)
    else:
        C-=1
        if c.isupper():i,j=j,i
        anchors[i].append((frozenset(c.lower()),1))
        anchors[j].append((frozenset(c.lower()),s))
@lru_cache(None)
def gap(v,ed):
    terms=[(X[j],s,j in ed) for j,s in N[v]]+[(h,s,False) for h,s in anchors[v]]
    support=sorted(set().union(*(x for x,s,e in terms)))
    best=0  # A disjoint gap gives zero or less in the relaxation.
    for n in range(len(support)+1):
        for t in combinations(support,n):
            # Separate k=n from k>n, when an outside label is available.
            for outside in (False, True):
                if not outside and not n:
                    continue
                a=[0]*4
                for x,sign,edited in terms:
                    h=len(x.intersection(t))
                    if edited and sign<0 and (outside or n>h):
                        h+=1
                    a[len(x)+edited-h]+=sign*h
                for k in (range(n+1,62) if outside else [n]):
                    best=min(best,sum(b*(D//(k+i)) for i,b in enumerate(a)))
                if outside:
                    # For all k >= 62 discard positive groups and replace
                    # denominators of negative groups by 62.
                    best=min(best,sum(min(b,0) for b in a)*(D//62))
    return best

# Start with observed terms and anchor constants. B stores mutual changes.
FF=[(i,j,s) for i,j,s in E if i in O and j in O]
def scaled(x,y):return len(x&y)*(D//len(x|y))
base=C*D+sum(s*scaled(X[i],X[j]) for i,j,s in FF)
A={i:[X[i]|{c} for _,c in opts(i)]+[X[i]|{'1'}] for i in O}
B={(i,j):min(s*scaled(x,y) for x,y in product(A[i],A[j]))-s*scaled(X[i],X[j]) for i,j,s in FF}
@lru_cache(None)
def one(i,skip):
    return min(sum(s*(scaled(x,X[j])-scaled(X[i],X[j])) for j,s in N[i] if j in O and j not in skip) for x in A[i])
def bound(ed):
    # Each edit uses one label against all untouched observations.
    delta=sum(one(i,tuple(j for j in ed if (min(i,j),max(i,j)) in B))
              for i in ed)
    mutual=sum(B.get(p,0) for p in combinations(ed,2))
    gaps=sum(gap(v,tuple(j for j,s in N[v] if j in ed)) for v in V)
    return base+delta+mutual+gaps

if __name__=='__main__':
    assert len(gg)==12 and C==-7 and base==F(65,2)*D
    print("Gap terms", [(V.index(i)+1,V.index(j)+1,s) for i,j,s in gg])
    for k,expected in enumerate([F(55,6),F(31,6),F(5,6)]):
        z=[(F(bound(e),D),e) for e in combinations(O,k)]
        print(k,len(z),min(z))
        assert min(z)[0]==expected
