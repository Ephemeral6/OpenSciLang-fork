"""Exact scores. Cells are numbered from zero, year first, then west to east.
O lists observations, V lists gaps, W fills the gaps and X is the filled grid.
E lists (earlier cell, later cell, sign). Digits denote fresh song types.
"""
from itertools import combinations, permutations, product
from fractions import Fraction as F
G="""a a a - p p
a a a - - a
d a ag - - -
d d gd - ag ag
b b b - - -
r b b b b -
r br - b b b
s r - r b br
y s s s s br
h y y - yc cs
l h h - c c"""
g=G.split()
O=[i for i,x in enumerate(g) if x!='-']
V=[i for i,x in enumerate(g) if x=='-']
L=sorted(set(''.join(g))-{'-'})
W=dict(zip(V,'a p d d d dg b ag b b r s b h cs'.split()))
X=[frozenset(W.get(i,x)) for i,x in enumerate(g)]
E=[(6*t+i,6*t+6+j,1 if i<j else -1) for t in range(10) for i,j in permutations(range(6),2)]
def J(x,y):return F(len(x&y),len(x|y))
def score(ed=(),w=W):
    z=X.copy()
    for i,x in w.items():z[i]=frozenset(x)
    for i,c in ed:
        assert i in O and c not in X[i]
        z[i]=X[i]|{c}
    return sum(s*J(z[i],z[j]) for i,j,s in E)
def opts(i):return [(i,c) for c in L+['0'] if c not in X[i]]
def location(i):
    sites = ("East Australia", "New Caledonia", "Tonga", "American Samoa",
             "Cook Islands", "French Polynesia")
    return f"{1998 + i // 6} {sites[i % 6]}"

def fixed():
    print("Gap order:", ", ".join(map(location, V)))
    assert (len(O), len(V), len(L), len(E)) == (51, 15, 11, 300)
    base=score()
    assert base==F(55,6)
    d={a:score([a])-base for i in O for a in opts(i)}
    # Correct double counting when both ends of a term change.
    q={}
    for i,j,s in E:
        if i in O and j in O:
            x,y=X[i],X[j]
            for a,b in product(opts(i),opts(j)+[(j,'1')]):
                u,v=x|{a[1]},y|{b[1]}
                q[a,b]=s*(J(u,v)-J(u,y)-J(x,v)+J(x,y))
    def pairs():
        for i,j in combinations(O,2):
            for a,b in product(opts(i),opts(j)):
                yield base+d[a]+d[b]+q.get((a,b),0),(a,b)
                if a[1]==b[1]=='0':
                    other=(j,'1')
                    yield base+d[a]+d[b]+q.get((a,other),0),(a,other)
    single=min((base+v,a) for a,v in d.items())
    pair=min(pairs())
    print("fixed",base,len(d),single,sum(1 for _ in pairs()),pair)
    assert single[0]==score([single[1]])==F(37,6)
    assert pair[0]==score(pair[1])==F(10,3)
    # Bound triples by the minimum single changes plus independent
    # lower bounds on the three interaction corrections.
    low={i:min(d[a] for a in opts(i)) for i in O}
    interaction={}
    for (a,b),v in q.items():
        key=a[0],b[0]
        interaction[key]=min(interaction.get(key,0),v)
    triple=min(base+sum(low[i] for i in e)
               +sum(interaction.get(p,0) for p in combinations(e,2))
               for e in combinations(O,3))
    assert triple==score([(11,'d'),(42,'b'),(54,'s')])==F(2,3)
    print("fixed triple",triple)
    ed=[(31,'r'),(32,'r'),(33,'r')]
    w={**W,28:'br',29:'br'}
    # Second calculation using year-by-year triangular sums.
    z=[set(w.get(i,x)) for i,x in enumerate(g)]
    for i,c in ed:z[i].add(c)
    def overlap(i,j):
        return F(len(z[i].intersection(z[j])),len(z[i].union(z[j])))
    annual=[sum(overlap(t+i,t+6+j)-overlap(t+j,t+6+i)
                for i,j in combinations(range(6),2)) for t in range(0,60,6)]
    print("annual",*annual)
    assert sum(annual)==score(ed,w)==F(-5,6)
    print("three edits",score(ed),score(ed,w),score(ed,w)/150)
    print("gaps",*(w[i] for i in V))
    four = [(11,'d'), (42,'b'), (54,'s'), (24,'g')]
    assert score(ed) == F(19,6) and score(four) == F(-11,6)
    for edits in (ed, four):
        print(", ".join(f"{location(i)} +{c}" for i,c in edits))
    print("four fixed", score(four), score(four)/150)
if __name__=='__main__':fixed()
