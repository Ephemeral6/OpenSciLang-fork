"""Independent certificate check by integer monomial arithmetic only."""
from collections import Counter
from pathlib import Path
import csv
import sys


def plus(*args):
    result=Counter()
    for a in args:
        result.update(a)
    return {t:q for t,q in result.items() if q}


def times(a,b):
    result=Counter()
    for (i,j,k),u in a.items():
        for (p,q,t),v in b.items():
            result[i+p,j+q,k+t]+=u*v
    return {t:q for t,q in result.items() if q}


def scale(a,t):
    return {p:q*t for p,q in a.items() if q*t}


def theta(a):
    return {p:q*p[2] for p,q in a.items() if p[2]}


def multiply(*args):
    value={(0,0,0):1}
    for a in args:
        value=times(value,a)
    return value


# D expanded in the squared tangent variables x,y and parameter z.
D={(1,1,0):1,(1,0,1):1,(0,1,1):1,(2,1,1):1,(1,2,1):1,
   (2,0,2):1,(1,1,2):2,(0,2,2):1}


def operator():
    # Compute the Euler derivatives without translating to ordinary ones.
    one_minus={(0,0,0):1,(1,1,0):-1}
    current=multiply({(1,0,1):1,(0,1,1):1},one_minus,one_minus)
    # Polynomials in z, by increasing positive power of theta.
    coeffs=[(0,-2,-6,8,-104,32),(0,-7,2,40,-232,80),
            (-1,12,2,64,-168,64),(1,-9,8,32,-48,16)]
    goal={}
    for k,values in enumerate(coeffs,1):
        row={(0,0,j):t for j,t in enumerate(values)}
        goal=plus(goal,scale(multiply(current,row,*([D]*(4-k))),2**(4-k)))
        current=plus(scale(times(D,theta(current)),2),
                     scale(times(theta(D),current),-2*k-1))
    return scale(goal,3)


def column(i,j,k):
    # Expand 2 D^(9/2) times the weighted divergence.
    a=Counter()
    for p,q,sign in [(i,j,1),(6-i,7-j,-1)]:
        assert 0<=p<=6 and 0<=q<=7 and 3<=p+q<=10
        for (u,v,h),value in D.items():
            for t in (0,1):
                m=p+u+t
                n=q+v
                factor=sign*value*(2*p+1-7*u)
                a[m,n,k+h]+=factor
                a[n,m,k+h]+=factor
    return plus(a)


def verify(path):
    with path.open(encoding="ascii") as f:
        lines=list(csv.DictReader(f))
    used=set()
    pieces=[]
    for row in lines:
        i,j,k,c=[int(row[q]) for q in ("i","j","k","three_times")]
        assert i+j<=6 and (i,j,k) not in used and 1<=k<=9 and c
        used.add((i,j,k))
        a=scale(column(i,j,k),c)
        assert a
        pieces.append(a)
    computed=plus(*pieces)
    goal=operator()
    assert computed==goal
    # Delete each nonzero term in turn and keep the other terms unchanged.
    counts=[len(plus(computed,scale(a,-1),scale(goal,-1))) for a in pieces]
    assert min(counts)>0
    print("terms,different monomials,detected omissions,least residual support",
          len(used),len(goal),len(counts),min(counts))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(Path(sys.argv[1]))
