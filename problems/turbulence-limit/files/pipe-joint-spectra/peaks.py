"""Sharp three-point peak bounds on a Cartesian product of intervals.

Use exact rationals. Ties permit any maximizing interior node. Flat triples
return the common value. Distances are the serialized profile coordinates.
"""
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys


def vertex(a,b,u,t,v):
    l,r = t-u,t-v
    assert a>0 and b>0 and min(l,r)>=0
    if l==r==0:
        return t,F(0)
    p = b*b*l-a*a*r
    x = p/(2*(b*l+a*r))
    top = t+p*p/(4*a*b*(a+b)*(b*l+a*r))
    # Direct evaluation in the Lagrange basis.
    direct = x*(x-b)*u/(a*(a+b)) + (x+a)*(b-x)*t/(a*b) + (x+a)*x*v/(b*(a+b))
    assert -a<=x<=b and direct==top
    return top,x


def at_j(y,L,H,j,t,maximize):
    a,b=y[j]-y[j-1],y[j+1]-y[j]
    assert L[j]<=t<=H[j] and t>=max(L)
    lhs=(L[j-1],min(H[j-1],t))
    rhs=(L[j+1],min(H[j+1],t))
    pairs=list(product(lhs,rhs))
    if not maximize:
        # Include a zero-slope vertex if the two scaled deficit ranges overlap.
        low=max(b*b*(t-lhs[1]),a*a*(t-rhs[1]))
        high=min(b*b*(t-lhs[0]),a*a*(t-rhs[0]))
        if low<=high:
            pairs.append((t-low/(b*b),t-low/(a*a)))
    values=[]
    for u,v in pairs:
        assert lhs[0]<=u<=lhs[1] and rhs[0]<=v<=rhs[1]
        top,x=vertex(a,b,u,t,v)
        values.append((top,j,u,t,v,x))
    return (max if maximize else min)(values)


def bounds(y,L,H):
    ceiling=max(L)
    assert len(y)==len(L)==len(H) and all(l<=h for l,h in zip(L,H))
    candidates=[j for j,h in enumerate(H) if h>=ceiling]
    assert min(candidates)>0 and max(candidates)<len(L)-1
    left=min(at_j(y,L,H,j,ceiling,False) for j in candidates)
    right=max(at_j(y,L,H,j,H[j],True) for j in candidates)
    return left,right,candidates


def one_curve(y,v):
    j=v.index(max(v))
    return at_j(y,v,v,j,v[j],True)[0]


def checks():
    y=list(map(F,(-3,-1,0,2,4)))
    L=list(map(F,(1,5,6,2,0)))
    H=list(map(F,(4,7,7,7,3)))
    low,high,cands = bounds(y,L,H)
    assert low[0]==6 and high[0]>7 and cands==[1,2,3]
    # Enumerate all integer assignments and all maxima, including ties.
    exact=[]
    for x in product(*(range(int(a),int(b)+1) for a,b in zip(L,H))):
        for j in [i for i,v in enumerate(x) if v==max(x)]:
            exact.append(vertex(y[j]-y[j-1],y[j+1]-y[j],*x[j-1:j+2])[0])
    assert min(exact)==low[0] and max(exact)==high[0]
    # Known unequal-grid vertex and the constant extension.
    assert vertex(F(1),F(2),F(7),F(9),F(7))==(F(37,4),F(1,2))
    assert vertex(F(1),F(2),F(7),F(7),F(7))==(F(7),0)


def run(out):
    with (out/"intervals.csv").open(encoding="utf8") as fp:
        rows=list(csv.DictReader(fp))
    reports=[]
    for c in dict.fromkeys(r["case"] for r in rows):
        subset=[r for r in rows if r["case"]==c]
        idx=[int(v["index0"]) for v in subset]
        y=[F(v["yplus"]) for v in subset]
        L=[F(v["lower_exact"]) for v in subset]
        p=[F(v["profile"]) for v in subset]
        prev=None
        for key in ("upper_lo_exact","upper_hi_exact"):
            H=[F(v[key]) for v in subset]
            lo,hi,js=bounds(y,L,H)
            assert lo[0]<=one_curve(y,L)<=hi[0]
            assert lo[0]<=one_curve(y,H)<=hi[0]
            if prev is not None:
                a,b=prev
                assert lo[0]<=a<=b<=hi[0]
                assert max(a-lo[0],hi[0]-b)<F(1,10**12)
            prev=(lo[0],hi[0])
            r=dict(case=c, factor=key, candidates=" ".join(str(idx[j]) for j in js),
                   grid_min=float(max(L)), grid_max=float(max(H)), grid_profile=float(max(p)),
                   quad_min=float(lo[0]), quad_max=float(hi[0]), quad_profile=float(one_curve(y,p)),
                   lower_curve_peak=float(one_curve(y,L)), upper_curve_peak=float(one_curve(y,H)))
            for tag,(height,j,u,t,v,x) in [("low",lo),("high",hi)]:
                r.update({tag+"_index0":idx[j],tag+"_y":float(y[j]+x),tag+"_triple":" ".join(
                    str(f) for f in (u,t,v)),tag+"_exact":str(height)})
            reports.append(r)
        print(c,len(js),*(f"{r[k]:.9f}" for k in ("grid_min","grid_max","quad_min","quad_max",
                                                "lower_curve_peak","upper_curve_peak")))
    with (out/"peaks.csv").open("w",encoding="utf8",newline="") as f:
        h=csv.DictWriter(f,fieldnames=reports[0].keys(),lineterminator="\n")
        h.writeheader()
        h.writerows(reports)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    checks()
    run(Path(sys.argv[1]))
