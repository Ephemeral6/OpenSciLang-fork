"""Construct a rational divergence certificate from ordinary derivatives."""
from pathlib import Path
from fractions import Fraction as Q
from sympy import Poly, expand, diff, symbols, ZZ
from recurrence import P,save
import sys

x,y,z=symbols("x y z")
s=x+y
r=x*y
D=(1+z*s)*(r+z*s)
# Stirling numbers convert repeated Euler differentiation into ordinary orders.
STIR=((1,),(0,1),(0,1,1),(0,1,3,1),(0,1,7,6,1))


def ordinary():
    a=[0]*5
    for j,row in enumerate(P):
        for k,p in enumerate(row):
            for t,h in enumerate(STIR[k]):
                a[t]+=p*h*z**(j+t)
    return a


def target():
    a=ordinary()
    assert a[0]==0
    top=1
    rhs=0
    for i in range(4):
        rhs+=a[i+1]*2**(3-i)*D**(3-i)*top
        top=expand(2*D*diff(top,z)-(3+2*i)*diff(D,z)*top)
    return Poly(s*(1-r)**2*rhs,x,y,z,domain=ZZ)


def divergence(i,j):
    v=(1+x)*x**i*y**j*((1+2*i)*D-7*x*diff(D,x))
    return v+v.xreplace({x:y,y:x})


def system():
    # Pairs for x^i y^j - x^(6-i)y^(7-j), then z in ascending powers.
    cols=[]
    labels=[]
    for total in range(6,2,-1):
        for i in range(total+1):
            j=total-i
            v=Poly(divergence(i,j)-divergence(6-i,7-j),x,y,z,domain=ZZ)
            for k in range(1,10):
                cols.append({(u,t,l+k):int(c) for (u,t,l),c in v.terms() if u<=t})
                labels.append((i,j,k))
    right={k:int(c) for k,c in target().terms() if k[0]<=k[1]}
    keys=sorted(set(right).union(*cols))
    rows=[{j:Q(col[k]) for j,col in enumerate(cols+[right]) if k in col} for k in keys]
    return labels,rows


def eliminate(rows,n):
    piv={}
    for row in rows:
        while row:
            j=min(row)
            assert j<n
            a=row[j]
            if j not in piv:
                piv[j]={k:u/a for k,u in row.items()}
                break
            for k,u in piv[j].items():
                v=row.get(k,0)-a*u
                if v:
                    row[k]=v
                elif k in row:
                    del row[k]
    # Free coefficients are zero.
    ans=[Q(0)]*n
    for j in sorted(piv,reverse=True):
        r=piv[j]
        ans[j]=r.get(n,0)-sum(u*ans[k] for k,u in r.items() if j<k<n)
    return len(piv),ans


def local():
    from sympy import simplify,sqrt
    root=1-sqrt(3)/2
    a=ordinary()
    for q,sigma in [(root,4),(Q(1,2),Q(1,2)),(-Q(1,2),Q(3,2))]:
        assert simplify(a[4].subs(z,q))==0
        assert simplify(3-a[3].subs(z,q)/diff(a[4],z).subs(z,q)-sigma)==0
    mu=6+8*sqrt(3)/3
    for j in range(1,5):
        assert simplify((diff(a[j],z)+a[j-1]-mu*a[j]).subs(z,root))==0
    coefficient=(16*root-mu*8*root**2)/(24*diff(a[4],z).subs(z,root))
    assert simplify(-24*root**4*coefficient-Q(1,9))==0


def guess(source):
    from sympy import Matrix,Rational
    import csv
    with (source/"coefficients.csv").open(encoding="utf8") as f:
        values=[Rational(r["A"]) for r in csv.DictReader(f)]
    assert len(values)==129
    a=Matrix([[(n-j)**k*values[n-j] if j<=n else 0
               for j in range(6) for k in range(1,5)] for n in range(1,129)])
    for end in (24,48,128):
        kernel=a[:end,:].nullspace()
        assert len(kernel)==1
        assert list(kernel[0]*16)==[u for row in P for u in row[1:]]


def main(out,source):
    guess(source)
    local()
    labels,rows=system()
    rank,solution=eliminate([r.copy() for r in rows],len(labels))
    vector=solution+[-1]
    assert all(sum(vector[k]*t for k,t in r.items())==0 for r in rows)
    assert all((u*3).denominator==1 for u in solution)
    data=[dict(i=i,j=j,k=k,three_times=int(3*q))
          for (i,j,k),q in zip(labels,solution) if q]
    save(out,"certificate",data)
    print("equations,columns,rank,saved",len(rows),len(labels),rank,len(data))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(Path(sys.argv[1]),Path(sys.argv[2]))
