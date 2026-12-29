"""Rational coupling LP with a monotone path as the initial basis."""
from fractions import Fraction as F
from itertools import product
from math import lcm


def pivot(B,i,d):
    """Replace column i of the basis. Input B is its inverse, d=B a."""
    assert d[i]!=0
    B[i]=[x/d[i] for x in B[i]]
    for k in range(len(B)):
        if k!=i and d[k]:
            B[k]=[x-d[k]*y for x,y in zip(B[k],B[i])]


def inverse(columns):
    # Gauss-Jordan elimination on the left half.
    m=len(columns)
    C=[[F(x) for x in v]+[F(i==j) for j in range(m)] for i,v in enumerate(zip(*columns))]
    for i in range(m):
        k=next(j for j in range(i,m) if C[j][i])
        C[k],C[i]=C[i],C[k]
        pivot(C,i,[row[i] for row in C])
    assert all(C[i][j]==int(i==j) for i in range(m) for j in range(m))
    return [v[m:] for v in C]


def simplex(A,b,c,first):
    """Minimize c.x subject to A.x=b and x>=0. Bland's tie breaking."""
    basis=first.copy()
    B=inverse([A[j] for j in basis])
    supports=[tuple(i for i,x in enumerate(a) if x) for a in A]
    count=0
    while True:
        x=[sum(q*v for q,v in zip(row,b)) for row in B]
        assert min(x)>=0
        y=[sum(c[j]*q for j,q in zip(basis,col)) for col in zip(*B)]
        price=[c[j]-sum(y[i] for i in s) for j,s in enumerate(supports)]
        if min(price)>=0:
            break
        j=next(k for k,p in enumerate(price) if p<0)
        direction=[sum(row[i] for i in supports[j]) for row in B]
        idx=min((k for k,d in enumerate(direction) if d>0),
                key=lambda k:(x[k]/direction[k],basis[k]))
        pivot(B,idx,direction)
        basis[idx]=j
        count+=1
    # Independently evaluate the primal and dual equations in original coordinates.
    assert all(sum(A[j][i]*v for j,v in zip(basis,x))==r for i,r in enumerate(b))
    assert all(sum(v*q for v,q in zip(a,y))<=z for a,z in zip(A,c))
    optimum=sum(c[j]*v for j,v in zip(basis,x))
    assert optimum==sum(r*q for r,q in zip(b,y))
    return optimum,count


def solve(ps,weights):
    """ps maps a stimulus to its probability mass function. Edge weights >0."""
    nodes=sorted(ps)
    order={k:i for i,k in enumerate(nodes)}
    supports=[sorted(ps[k]) for k in nodes]
    states=list(product(*supports))
    index={s:i for i,s in enumerate(states)}
    b=[F(1)]
    events=[]
    tests=[]
    # Consecutive states change one coordinate at a time. Their differences
    # give a basis in each simplex. Tied cutpoints use a zero initial weight.
    for i,k in enumerate(nodes):
        assert sum(ps[k].values())==1 and min(ps[k].values())>0
        cumulative=F(0)
        for j,v in enumerate(supports[i][:-1]):
            tests.append((i,v))
            b.append(ps[k][v])
            cumulative+=ps[k][v]
            events.append((cumulative,i,j+1))
    point=[a[0] for a in supports]
    first=[index[tuple(point)]]
    for cut,i,j in sorted(events):
        point[i]=supports[i][j]
        first.append(index[tuple(point)])
    A=[(1,)+tuple(int(p[i]==v) for i,v in tests) for p in states]
    unit=lcm(*(w.denominator for w in weights.values()))
    edges=[(order[i],order[j],int(w*unit)) for (i,j),w in weights.items()]
    cost=[sum(w for i,j,w in edges if t[i]!=t[j]) for t in states]
    lower,n=simplex(A,b,cost,first)
    negupper,m=simplex(A,b,[-z for z in cost],first)
    assert lower<=-negupper
    return lower/unit,-negupper/unit,len(states),n+m


def checks():
    p={i:{x:F(1,2) for x in t} for i,t in enumerate(["AB","BC","CA"])}
    adj={(0,1):F(1),(1,2):F(1),(0,2):F(1)}
    a,b,_,_=solve(p,adj)
    assert a==2 and b==3
    p={i:{x:F(1,2) for x in "AB"} for i in range(3)}
    a,b,_,_=solve(p,adj)
    assert a==0 and b==2
    p={0:{"a":F(1,2),"b":F(1,2)},1:{"c":F(1,4),"d":F(1,4),"b":F(1,2)},
       2:{"e":F(1,3),"c":F(1,3),"d":F(1,3)}}
    a,b,_,_=solve(p,{(0,1):F(1),(1,2):F(1)})
    assert a==1 and b==2


if __name__=="__main__":
    checks()
