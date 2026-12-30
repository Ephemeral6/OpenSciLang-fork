"""Certify realized binary64 residuals with exact integers, order by order."""
from pathlib import Path
from fractions import Fraction as Q
import sys
import csv
from forward import FAMILIES,coefficients
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"lswt-exact-recurrence"))
from recurrence import series,save

UNIT=1<<192
BASE=64
LIMIT=131072


def integer(x):
    a,b=x.as_integer_ratio()
    assert UNIT%b==0
    return a*(UNIT//b)


def ceildiv(x,y):
    assert y>0
    return -((-x)//y)


def jet(p,k):
    # Independent, unscaled Euler polynomials in k=n-j.
    a=b=c=0
    for x in p[::-1]:
        c=c*k+2*b
        b=b*k+a
        a=a*k+x
    return a,b,c


def residual(n,history,lag):
    # Apply the equation before triangular solution. All data in UNIT ticks.
    p=FAMILIES[lag]
    d,dp,dpp=jet(p[0],n)
    a=b=c=0
    for j,row in enumerate(p):
        x,y,z=history[-1-j]
        f,g,h=jet(row,n-j)
        a+=(f*x)<<(lag-j)
        b+=(f*y-2*g*x)<<(lag-j)
        c+=(f*z-g*y+h*x)<<(lag-j)
    # Invert the current triangular block over the common denominator 2^lag*d^3.
    b=b*d+2*dp*a
    c=c*d*d+dp*b-dpp*a*d
    a*=d*d
    b*=d
    return ceildiv(max(abs(a),abs(b),abs(c)),(1<<lag)*d**3)


def display(a,b):
    assert b>0 and a>=0
    return str(ceildiv(a*10**24,b))+"e-24"


def greater(a,b):
    return a[0]*b[1]>b[0]*a[1]


def certify(lag,constants,ref,N):
    K,entry,seed,out=[int(constants[k]) for k in ("K","entry","seed","output")]
    print(lag,K,entry,seed,out,flush=True)
    history=[]
    warm=[]
    table=[]
    worst=(0,1)
    worst_at=0
    for n,current in enumerate(coefficients(N,lag)):
        assert current[3]==current[0]/4 if n else current[3]==-.25
        x=tuple(map(integer,current[:3]))
        history.append(x)
        if n<=BASE:
            dist=max(abs(Q(t)-y*UNIT/(1<<n)) for t,y in zip(x,ref[n]))
            error=ceildiv(dist.numerator,dist.denominator)
            warm.append(error)
            if n==BASE:
                budget=seed*max(warm[-lag:])
            added=0
        else:
            added=residual(n,history,lag)
            budget=ceildiv((2*n*n-3*n+2*K)*budget,2*n*n)+entry*added
            error=out*budget
        if len(history)>lag:
            history.pop(0)
        if not n:
            continue
        denominator=min(abs(v) for v in x)-error
        assert denominator>0
        if n<len(ref):
            assert all(abs(Q(t)-y*UNIT/(1<<n))<=error for t,y in zip(x,ref[n]))
        if greater((error,denominator),worst):
            worst=(error,denominator)
            worst_at=n
        if n==BASE or n>BASE and n&(n-1)==0:
            table.append(dict(lag=lag,n=n,residual_ticks=added,absolute_ticks=error,
                              min_ticks=min(map(abs,x)),relative_upper=display(error,denominator),
                              worst_n=worst_at,all_relative_upper=display(*worst)))
    print("certified",lag,table[-1],flush=True)
    return table


def main(source,out):
    with (source/"constants.csv").open(encoding="ascii") as f:
        const={int(r["lag"]):r for r in csv.DictReader(f)}
    ref=series(2048)
    rows=[]
    for lag in [3,4]:
        rows+=certify(lag,const[lag],ref,LIMIT)
    save(out,"certified",rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*map(Path,sys.argv[1:3]))
