# Python >=3.10, NumPy. Run with assertions enabled.
# Fig 1 Garland et al 2011 DOI 10.1016/j.cub.2011.03.019
# S2 https://ars.els-cdn.com/content/image/1-s2.0-S0960982211002910-mmc1.pdf
# sha256 10fc0a5e043357fd0d771987e726fa8b5f210f3a6a7055faea9f12586743581c
# Sites in Fig 1 west-east order. a g p d b c r s y h l correspond to
# black grey pink dark-blue blue light-blue dark-red light-red yellow dark-green light-green.
from itertools import permutations
from fractions import Fraction as F
import itertools as it,collections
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
X=list(map(frozenset,g))
E=[(6*t+i,6*t+6+j,1 if i<j else -1) for t in range(10) for i,j in permutations(range(6),2)]
def J(x,y):return F(len(x&y),len(x|y))
# Garland S2 transcribed as singer counts/song cycles per type in fixed.g order
data="""2/8 5/30 5/9 - 1/2 1/4
1/4 6/22 5/11 - - 6/21
2/12 6/24 2/2,4/9 - - -
2/4 6/28 1/2,5/14 - 1/2,3/13 2/8,2/8
6/30 5/17 6/26 - - -
6/36 6/17 6/14 2/1 4/12 -
6/35 1/5,3/18 - 1/4 2/8 3/8
5/18 6/31 - 2/2 1/1 2/4,4/15
3/14 3/16 6/32 2/4 1/5 5/9,1/3
1/4 6/27 6/27 - 1/6,4/9 4/17,2/10
2/10 6/24 2/4 - 3/6 6/9""".split()
assert len(data)==len(g)==66
assert [i for i,x in enumerate(data) if x!='-']==O
S={i:dict(zip(g[i],(tuple(map(int,z.split('/'))) for z in data[i].split(',')),strict=True)) for i in O}
N={i:sum(x for x,y in S[i].values()) for i in O}
C={i:sum(y for x,y in S[i].values()) for i in O}
assert [sum(C.get(i,0) for i in range(j,66,6)) for j in range(6)]==[175,259,150,11,64,116]
if __name__=='__main__':
 print(sum(N.values()),collections.Counter(N.values()),sum(C.values()))
 M=[i for i in O if len(g[i])==2]
 print("mix",M,[N[i] for i in M])
 pairs=[(i,j) for i,j in it.combinations(O,2) if i//6==j//6 and i+6 in O and j+6 in O]
 assert len(pairs)==64
 P=collections.Counter()
 for choice in it.product(*(S[i] for i in M)):
    x=g.copy()
    prob=F(1)
    for i,c in zip(M,choice):
        x[i]=c
        prob*=F(S[i][c][0],N[i])
    z=sum((x[i]==x[j+6])-(x[j]==x[i+6]) for i,j in pairs)
    P[F(z,64)]+=prob
 assert sum(P.values())==1
 assert (min(P),sum(k*v for k,v in P.items()),max(P))==(F(9,32),F(145,384),F(15,32))
 print('min mean max',min(P),sum(k*v for k,v in P.items()),max(P))
 print(sorted(P.items()))
 for n in range(1,7):
    p=[(i,j) for i,j in pairs if min(N[k] for k in [i,j,i+6,j+6])>=n]
    print(n,len(p),sum(J(X[i],X[j+6])-J(X[j],X[i+6]) for i,j in p)/len(p) if p else '-')

# Solve full grid via exact variable elimination. Each factor is indexed
# by ascending cell IDs. Preserve argmax for a checked joint witness.
# The gap graph has one cycle and isolated vertices. Contract connected
# equal novel labels, forget repeated novel labels off edges, and color
# remaining novel components with three colors (minors still at most
# unicyclic). Thus 0,1,2 suffice for any number of novel labels.
import numpy as np
def solve(sign):
 domain={i:list(x) if i in O else L+list('012') for i,x in enumerate(g)}
 factors=[((i,j),sign*s*np.equal.outer(domain[i],domain[j])) for i,j,s in E]
 factors=[(tuple(v for v in vs if len(domain[v])>1),a.squeeze()) for vs,a in factors]
 left={v for v in domain if len(domain[v])>1}
 back=[]
 while left:
    def scope(i):return sorted({v for ns,a in factors if i in ns for v in ns})
    i=min(left,key=lambda i:(np.prod([len(domain[v]) for v in scope(i)]),i))
    ns=scope(i)
    axis=ns.index(i)
    t=sum(a.reshape([len(domain[v]) if v in vs else 1 for v in ns]) for vs,a in factors if i in vs)
    ns.remove(i)
    back.append((i,ns,t.argmax(axis=axis)))
    factors=[(vs,a) for vs,a in factors if i not in vs]+[(ns,t.max(axis=axis))]
    left.remove(i)
 z=int(sum(a for _,a in factors))*sign
 idx=dict.fromkeys(domain,0)
 for i,ns,t in reversed(back):idx[i]=int(t[tuple(idx[v] for v in ns)])
 x=[domain[i][idx[i]] for i in range(66)]
 assert sum(s*(x[i]==x[j]) for i,j,s in E)==z
 assert z=={-1:0,1:82}[sign]
 print(z,F(z,150),''.join(x),'gaps',''.join(x[i] for i in V),'mixed',''.join(x[i] for i in O if len(g[i])==2))
solve(-1)
solve(1)
