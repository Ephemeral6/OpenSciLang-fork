"""Costs of comparing fixed forecasts when the subsequent scale is unknown.
Requires Python 3.10+ and only the standard library. No model code is run.
"""
from pathlib import Path
from hashlib import sha256
from decimal import Decimal,ROUND_HALF_EVEN
from statistics import median
from itertools import combinations
from fractions import Fraction
from argparse import ArgumentParser
import json

SOURCE=Path("../question-before-principle/results.json")
DIGEST="3fa56539572992abcac70634fe8bddd73e8cc785ed1d82b1fa836afc27a73dc1"
NAMES=["H1","H2","H3","H4","P1","P3","RIDGE","ROW"]
SLOPES=["1","1.1","1.25","1.5","2","5","any"]
CUTS=[1,3,5,10]


def panel(source,site,clipped=False,decimal=False):
    raw=source.read_bytes()
    assert sha256(raw).hexdigest()==DIGEST
    obj=json.loads(raw,parse_float=Decimal)
    def table(k):return obj["trials"][k+"_final"]["trace"][site]
    ref=table("H4")
    dates=[q["i"] for q in ref]
    y=[q["y"] for q in ref]
    def values(k):
        if k=="RIDGE":return [q["b"] for q in ref]
        if k=="ROW":return obj["alternative"][site]["predictions"]
        log=table(k)
        assert [q["i"] for q in log]==dates and all(abs(q["y"]-u)<Decimal("1e-10") for q,u in zip(log,y))
        return [q["p"] for q in log]
    preds={k:values(k) for k in NAMES}
    assert dates==sorted(set(dates))
    numbers=y+sum(preds.values(),[])
    digits=max(-v.as_tuple().exponent for v in numbers) if decimal else 6
    mult=10**digits
    def scale(v):return int((v*mult).to_integral_value(rounding=ROUND_HALF_EVEN))
    p={k:[max(0,scale(v)) if clipped else scale(v) for v in seq] for k,seq in preds.items()}
    return dates,[scale(v) for v in y],p,mult


def parts(a,b,y):
    # Between any consecutive boundary points, only the count difference matters.
    # The true values are used in the decomposition, never in the choice of query.
    knots=sorted(set(a+b+y))
    position={x:j for j,x in enumerate(knots)}
    width=[v-u for u,v in zip(knots,knots[1:])]
    low=[0]*len(width)
    high=[0]*len(width)
    updates=[]
    for p,q,r in zip(a,b,y,strict=True):
        i,j=sorted((position[p],position[q]))
        k=min(j,max(i,position[r]))
        for m in range(i,j):
            low[m]-=1
            high[m]+=1
        # Fixed sign +1 where p and r are on the same side of the cut.
        good=(k,j) if p<q else (i,k)
        bad=(i,k) if p<q else (k,j)
        updates.append((good,bad))
    return knots,width,low,high,updates


def areas(sign,width):
    return (sum(d*v for d,v in zip(sign,width) if d>0),
           -sum(d*v for d,v in zip(sign,width) if d<0))


def limits(positive,negative,slope):
    k=Fraction(slope)
    return positive*k.denominator-negative*k.numerator


def passes(P,N,k):
    if k=="any":return N==0 and P>0
    return limits(P,N,k)>0


def hinge(knots,sign,width,mult):
    # Double slope to the left or to the right of a single breakpoint.
    margin=sum(x*w for x,w in zip(sign,width))
    prefix=[0]
    for x,w in zip(sign,width):prefix.append(prefix[-1]+x*w)
    def candidates(L,R):return {"low":margin+L,"high":margin+R}
    trials=[(m,t,side) for t,n in zip(knots,prefix)
             for side,m in candidates(n,margin-n).items()]
    m,t,side=min(trials)
    fixed={}
    for x in CUTS:
        u=sum(d*max(0,min(x*mult-p,w)) for d,p,w in zip(sign,knots,width))
        fixed[str(x)]=candidates(u,margin-u)
    return {"minimum":m,"breakpoint":t,"double":side,"fixed":fixed}


def evaluate(a,b,y,times,mult,keep=False):
    target=sum(abs(q-r)-abs(p-r) for p,q,r in zip(a,b,y))
    assert target!=0
    if target<0:a,b=b,a
    knots,width,low,high,updates=parts(a,b,y)
    seq=sorted(range(len(y)),key=lambda i:(-abs(a[i]-b[i]),times[i]))
    cost={k:None for k in SLOPES}
    progression=[]
    for j in range(len(y)+1):
        if j:
            good,bad=updates[seq[j-1]]
            for x in range(*good):low[x]+=2
            for x in range(*bad):high[x]-=2
        P,N=areas(low,width)
        for k in cost:
            if cost[k] is None and passes(P,N,k):cost[k]=j
        if keep:progression.append([j,P,N,*areas(high,width)])
    assert low==high and P-N==abs(target)
    assert cost["1"] is not None
    data=dict(original=target,positive=P,negative=N,ratio=str(Fraction(P,N)) if N else "inf",
              costs=cost,step=hinge(knots,low,width,mult))
    if keep:
        data.update(queries=[times[i] for i in seq],prefix=progression,
                    intervals=[[u,v,d] for u,v,d in zip(knots,knots[1:],low) if d!=0])
    return data


def analyze(path,site,clipped=False,decimal=False):
    t,y,p,mult=panel(path,site,clipped,decimal)
    table={}
    for i,j in combinations(NAMES,2):
        r=evaluate(p[i],p[j],y,t,mult,not clipped and not decimal and (i,j)==("H4","ROW"))
        pair=i+"/"+j
        r["winner"]=i if r["original"]>0 else j
        table[pair]=r
    scores={k:sum(abs(u-v) for u,v in zip(a,y)) for k,a in p.items()}
    winners=sorted(scores,key=scores.get)
    assert len(set(scores.values()))==len(NAMES)
    by_slope={}
    for k in SLOPES:
        available=[v["costs"][k] for v in table.values() if v["costs"][k] is not None]
        by_slope[k]=dict(certified=len(available),median_conditional=median(available) if available else None,
          ties=sum(limits(v["positive"],v["negative"],k)==0 for v in table.values()) if k!="any" else 0,
          top=all(v["costs"][k] is not None for key,v in table.items() if winners[0] in key.split("/")))
    step=sum(r["step"]["minimum"]<0 for r in table.values())
    fixed=sum(any(z<0 for rec in v["step"]["fixed"].values() for z in rec.values()) for v in table.values())
    return dict(count=len(y),unit=mult,order=winners,slopes=by_slope,
        single_break_reversals=step,fixed_set_reversals=fixed,pairs=table)


def both(path,clipped=False,decimal=False):
    sites={s:analyze(path,s,clipped,decimal) for s in "AB"}
    common={}
    for x in CUTS:
        for side in ("low","high"):
            ls=[]
            for name,a in sites["A"]["pairs"].items():
                b=sites["B"]["pairs"][name]
                if (a["winner"]==b["winner"] and
                    all(p["step"]["fixed"][str(x)][side]<0 for p in (a,b))):
                    ls.append(name)
            common[str(x)+"_"+side]=ls
    return dict(sites=sites,common=common)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    obj={"main":both(a.source),"clipped":both(a.source,True),"decimal":both(a.source,False,True)}
    for group,val in obj.items():
        print(group, val["common"])
        for site,v in val["sites"].items():
            print(site, v["order"],[(k,w["certified"],w["ties"],w["top"]) for k,w in v["slopes"].items()],
                  v["single_break_reversals"],v["fixed_set_reversals"])
            if group=="main":
                print({k:l for k,l in v["pairs"]["H4/ROW"].items() if k not in ("intervals","prefix","queries")})
    if a.out:
        with a.out.open("x",encoding="utf8") as f:json.dump(obj,f,indent=1)
