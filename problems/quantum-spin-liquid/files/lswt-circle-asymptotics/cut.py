"""Check the shrinking real interval by integrated Taylor polynomials."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from sympy import symbols,Poly,QQ
import csv
import sys

t,X,Y=symbols("t X Y")


def poly(x):
    return Poly(x,X,Y,domain=QQ)


def expand(p):
    q=p.expand()
    return [poly(q.coeff(t,i)) for i in range(4)]


def integrate(v):
    # Integral in q with weight 1-q^2; arcsine average in the other variable.
    value=Q(0)
    for (i,j),c in v.terms():
        value+=Q(int(c.p),int(c.q))*Q(4,(2*i+1)*(2*i+3))*Q(comb(2*j,j),4**j)
    return value


def from_integral(stop):
    a=1-(1-X)*t
    radicand=(1-t+t*X/2)*(a+(a-1)**2*Y/4)
    numerator=(2*a-(a-1)*Y)*(1-t)
    denominator=2*a*(1-t+a)+(1-t)*(a-1)**2*Y
    h,u,v=map(expand,[radicand,numerator,denominator])
    assert h[0]==poly(1) and v[0]==poly(4)
    root=[poly(1)]
    ans=[]
    for k in range(stop+1):
        if k:
            part=sum((2*k-i)*h[i]*root[k-i] for i in range(1,min(k,3)+1))
            root.append((-part).exquo_ground(2*k))
        val=sum(u[i]*root[k-i] for i in range(0,min(k,3)+1))
        for i in range(1,min(k,3)+1):
            val-=v[i]*ans[k-i]
        ans.append(val.exquo_ground(4))
    return [integrate(p) for p in ans]


def check(folder,out):
    vals=from_integral(12)
    with (folder/"local.csv").open(encoding="utf8") as f:
        local=[Q(r["multiplier"]) for r in csv.DictReader(f)
               if r["side"]=="-1" and r["column"]=="A"]
    assert len(local)==len(vals) and vals[0]==Q(2,3)
    rows=[]
    for j,(x,y) in enumerate(zip(vals,local)):
        assert x==-y and x!=y
        rows.append(dict(j=j,integral=x,opposite_A=-y,residual=x+y,flipped=x-y))
    out.mkdir(exist_ok=True,parents=True)
    with (out/"cut.csv").open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("integral",vals[:3],"checked",len(rows))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:3]))
