"""Direct small enumerations and sensitivity to six-place rounding."""
from itertools import combinations,product
from statistics import median
from pathlib import Path
from decimal import Decimal
import json
import argparse
from bound import cap,pair,DEFAULT
from coupled import optimize
from enclose import measure


def check_small():
    t=[0,2,14,20,31,44,62,80]
    f=[1,1,3,4,3,0,1,5]
    g=[4,6,1,3,4,2,4,0]
    assert pair(t,f,f,f)["by_gap"] is None
    assert pair(t,f,f,g)["by_gap"]==pair(t,g,f,g)["by_gap"]
    assert pair(t,f,f,g)["direction"]==1 and pair(t,g,f,g)["direction"]==-1
    for y in (f,g,[1,1,2,3,2,1,1,4]):
        r=pair(t,y,f,g)
        good,bad=(f,g) if r["direction"]>0 else (g,f)
        enough=[]
        widths=[]
        best=None
        for bits in product((0,1),repeat=len(y)):
            queried=[i for i,v in enumerate(bits) if v]
            unseen=[i for i,v in enumerate(bits) if not v]
            outcomes=[]
            for flags in product((0,1),repeat=len(unseen)):
                sample=y.copy()
                for i,tag in zip(unseen,flags):sample[i]=(f,g)[tag][i]
                outcomes.append(sum(abs(v-b)-abs(v-a) for v,a,b in zip(sample,good,bad)))
            gap=sum(abs(f[i]-g[i]) for i in unseen)
            assert max(outcomes)-min(outcomes)==2*gap
            if min(outcomes)>0:enough.append(len(queried))
            if len(queried)==6:widths.append(2*gap)
            if len(queried)<=6 and all(abs(t[i]-t[j])>=12 for i,j in combinations(queried,2)):
                best=min(outcomes) if best is None else max(best,min(outcomes))
        assert min(enough)==r["oracle"]
        assert min(widths)==2*r["before_zero"]
        assert best==r["spaced_best_lower6"]


def check_sliding():
    series=[-3,2,-1,0,1,5,-2,2,1,4]
    x=[v*10**8 for v in series]
    t=list(range(288,293))
    y=[measure(x[i:i+6]) for i in range(5)]
    p={"f":y,"g":[v+200000 for v in y]}
    for sel in [[],[289],[288,292]]:
        result=optimize(x,t,y,p,50000000,{"f/g":sel})["f/g"]
        lock={j-288+k for j in sel for k in range(6)}
        options=[(v,) if i in lock else tuple(max(min(x),min(max(x),v+u))
                   for u in (-50000000,0,50000000)) for i,v in enumerate(x)]
        best=None
        for w in product(*options):
            ys=[measure(w[i:i+6]) for i in range(5)]
            val=sum(abs(b-c)-abs(a-c) for a,b,c in zip(p["f"],p["g"],ys))
            if best is None or val<best:best=val
        assert result["worst"]==best
    print("Small independent-label and shared-month enumerations agree.")


def precision(source,finite):
    prev=json.loads(source.read_bytes(),parse_float=Decimal)
    f=json.loads(finite.read_bytes())
    for s in ("A","B"):
        def series(k):return prev["trials"][k+"_final"]["trace"][s]
        ref=series("H4")
        numbers={k:[x["p"] for x in series(k)] for k in ("P1","P3","H1","H2","H3","H4")}
        numbers["ROW"]=prev["alternative"][s]["predictions"]
        numbers["RIDGE"]=[x["b"] for x in ref]
        t=[x["i"] for x in ref]
        y=[x["y"] for x in ref]
        changed=[]
        for k,r in f[s]["pairs"].items():
            a,b=k.split("/")
            unrounded=pair(t,y,numbers[a],numbers[b])
            for field in ("direction","by_gap","by_time","oracle","top6"):
                if unrounded[field]!=r[field]:changed.append((k,field))
        print(s,"changes with original decimals",changed)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=DEFAULT)
    p.add_argument("--finite",type=Path,default=Path("finite.json"))
    args=p.parse_args()
    check_small()
    check_sliding()
    precision(args.source,args.finite)
