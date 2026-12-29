"""Independent calculations of critical weights, scale witnesses and prefix costs.
No runtime calls to prediction services. The small exhaustive controls use the
interval routine in weights.py solely as the object under test.
"""
from decimal import Decimal,getcontext
from fractions import Fraction as F
from itertools import product,combinations
from statistics import median
from pathlib import Path
import argparse,json

getcontext().prec=70
DATA=Path("../question-before-principle/results.json")
PRIOR=Path("../blind-consequence-cost/finite.json")


def read(p):return json.loads(p.read_bytes())


def table(path,s):
    r=json.loads(path.read_bytes(),parse_float=Decimal)
    def trace(k):return r["trials"][k+"_final"]["trace"][s]
    p={k:[round(10**6*v["p"]) for v in trace(k)] for k in ("P3","P1","H4","H3","H2","H1")}
    p["RIDGE"]=[round(10**6*v["b"]) for v in trace("H1")]
    p["ROW"]=[round(10**6*v) for v in r["alternative"][s]["predictions"]]
    y=[round(10**6*v["y"]) for v in trace("H1")]
    return p,y


def advantage(f,g,y,fn=lambda a:a):
    return sum(abs(fn(b)-fn(c))-abs(fn(a)-fn(c)) for a,b,c in zip(f,g,y,strict=True))


def binary(f,g,y,z):
    return sum(((b>z)!=(c>z))-((a>z)!=(c>z)) for a,b,c in zip(f,g,y,strict=True))


def explicit(f,g,y):
    z=sorted(set(f+g+y))
    d=[(v-u)*binary(f,g,y,u) for u,v in zip(z,z[1:])]
    return sum(max(0,x) for x in d),sum(max(0,-x) for x in d)


def verify_prefix(pair,f,g,y):
    seq=sorted(range(len(f)),key=lambda i:abs(f[i]-g[i]),reverse=True)
    assert pair["winner"]
    cache={}
    for k,j in pair["costs"].items():
        def test(n):
            if n not in cache:
                visible=set(seq[:n])
                worst=[v if i in visible else g[i] for i,v in enumerate(y)]
                cache[n]=explicit(f,g,worst)
            p,m=cache[n]
            if k=="any":return p>0 and m==0
            return p>F(k)*m
        if j is None:assert not test(len(y))
        else:assert test(j) and (not j or not test(j-1))
    P,N=explicit(f,g,y)
    assert (P,N)==(pair["positive"],pair["negative"])
    assert P-N==advantage(f,g,y)==abs(pair["original"])
    if N:assert F(pair["ratio"])==F(P,N)
    step=pair["step"]
    h=step["breakpoint"]
    def hinge(z,side):
        def transform(x):return x+(min(0,x-z) if side=="low" else max(0,x-z))
        return advantage(f,g,y,transform)
    assert step["minimum"]==hinge(h,step["double"])
    for x,z in step["fixed"].items():
        for key,m in z.items():assert hinge(int(x)*10**6,key)==m


def verify_common(tables,key,v):
    w=v["winner"]
    other=next(n for n in key.split("/") if n!=w)
    allknots=sorted(set(u for p,y in tables for array in (p[w],p[other],y) for u in array))
    intervals=list(zip(allknots,allknots[1:]))
    d={(a,b):F(z) for a,b,z in v["nonzero"]}
    assert len(v["nonzero"])==len(d) and set(d)<=set(intervals)
    assert all(0<x<=1 for x in d.values())
    theta=F(v["theta"])
    val=F(v["capacity"])
    assert 0<=theta<=1
    erasure=[]
    for j,((p,y),expected) in enumerate(zip(tables,v["total_margins"])):
        f,g=p[w],p[other]
        assert advantage(f,g,y)==expected>0
        erasure.append([F((a-b)*binary(f,g,y,a),expected) for a,b in intervals])
        assert sum(erasure[-1])==-1
    # Weak duality and an explicit choice with identical value prove optimality.
    upper=sum(max(0,theta*aa+(1-theta)*bb) for aa,bb in zip(*erasure))
    actual=[sum(value*d.get(interval,0) for interval,value in zip(intervals,r)) for r in erasure]
    assert actual==list(map(F,v["site_erasures"]))
    assert min(actual)==val==upper
    if val>0:
        r=F(v["ratio"])
        assert r==1+1/val
        for k in (r,(r+1)/2,r+1):
            scale={allknots[0]:F(0)}
            for a,b in intervals:
                scale[b]=scale[a]+(b-a)*(1+(k-1)*d.get((a,b),0))
            margins=[advantage(p[w],p[other],y,scale.__getitem__) for p,y in tables]
            if k==r:assert max(margins)==0
            elif k<r:assert max(margins)>0
            else:assert max(margins)<0
    else:assert v["ratio"] is None


def tiny():
    from weights import parts,areas
    n=0
    # All 4^6 ordered two-case arrays and all 4 sets of queried cases.
    # The endpoints of the two unknowns and all scale vertices are included.
    grid=range(4)
    scales=[]
    for v in product((1,2),repeat=3):scales.append([0,v[0],v[0]+v[1],sum(v)])
    for row in product(grid,repeat=6):
        f,g,y=row[:2],row[2:4],row[4:]
        for mask in product((False,True),repeat=2):
            z,width,low,high,upd=parts(f,g,y)
            for i,seen in enumerate(mask):
                if seen:
                    (a,b),(c,d)=upd[i]
                    for j in range(a,b):low[j]+=2
                    for j in range(c,d):high[j]-=2
            L,N=areas(low,width)
            U,M=areas(high,width)
            check=[]
            for u in product(*[[v] if q else grid for v,q in zip(y,mask)]):
                for s in scales:
                    check.append(sum(abs(s[b]-s[c])-abs(s[a]-s[c]) for a,b,c in zip(f,g,u)))
            assert (min(check),max(check))==(L-2*N,2*U-M)
            n+=1
    return n


def main(src,prior,single,both):
    tables=[table(src,s) for s in "AB"]
    prev=read(prior)
    results=read(single)
    fixed=results["main"]["sites"]
    for (site,v),(p,y) in zip(fixed.items(),tables,strict=True):
        assert v["order"]==sorted(p,key=lambda k:sum(abs(a-b) for a,b in zip(p[k],y)))
        for key,pair in v["pairs"].items():
            a,b=key.split("/")
            if a!=pair["winner"]:a,b=b,a
            verify_prefix(pair,p[a],p[b],y)
            assert pair["costs"]["1"]==prev[site]["pairs"][key]["by_gap"]
        for k,d in v["slopes"].items():
            available=[z["costs"][k] for z in v["pairs"].values() if z["costs"][k] is not None]
            assert d["certified"]==len(available)
            if available:assert d["median_conditional"]==median(available)
        alt=results["decimal"]["sites"][site]
        assert v["slopes"]==alt["slopes"]
        print(site,"all original costs and new certification thresholds checked.")
    simultaneous=read(both)
    expected={k for k in fixed["A"]["pairs"] if
           fixed["A"]["pairs"][k]["winner"]==fixed["B"]["pairs"][k]["winner"]}
    assert expected==set(simultaneous["pairs"])
    for key,v in simultaneous["pairs"].items():verify_common(tables,key,v)
    print(len(expected),"common-order pairs have matching witnesses and bounds.")
    print(tiny(),"finite cases with exhaustive outcome completions and slope corners.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=DATA)
    p.add_argument("--prior",type=Path,default=PRIOR)
    p.add_argument("--single",type=Path,default=Path("margins.json"))
    p.add_argument("--both",type=Path,default=Path("common.json"))
    a=p.parse_args()
    main(a.source,a.prior,a.single,a.both)
