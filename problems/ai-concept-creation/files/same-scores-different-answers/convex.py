"""A check of a counterexample proposed before the teaching stage.
The primary check uses only exact rational operations on decimal inputs."""
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_right
import json,csv

def tables(s):
    with open("panel%d.csv"%s,encoding="ascii") as f:raw=list(csv.reader(f))
    with open("truth%d.csv"%s,encoding="ascii") as f:target=list(csv.reader(f))
    meta=json.loads(Path("cases%d.json"%s).read_bytes(),parse_float=F)
    assert len(meta)==len(target)==len(raw)//17
    for k,((col,z),v) in enumerate(zip(target,meta,strict=True)):
        # Use the reference recorded in the archive. Values in the CSV are
        # taken as the exact decimals displayed, without treating them as a continuum.
        c=F(v["prediction"])/F(v["scale"])
        pairs=[(F(row[0])-c,F(row[int(col)])) for row in raw[17*k:17*k+17]]
        yield "%d-%02d"%(s,k+1),pairs,c,F(z)

def assess(rounds,weight,fill=0):
    cases=[case for s in rounds for case in tables(s)]
    flat=[p for _,pairs,_,_ in cases for p in pairs]
    # In version B add the target mirrors as exact constraints.
    # In version C add only those already disclosed as feedback.
    extra=[(z-c,pairs[0][1]) for name,pairs,c,z in cases if int(name[0])<=fill]
    allpairs=sorted(set(flat+extra+[(F(0),F(0))]))
    x=[p[0] for p in allpairs]
    y=[v-weight*t*t for t,v in allpairs]
    assert len(x)==len(set(x))
    m=[(y[j+1]-y[j])/(x[j+1]-x[j]) for j in range(len(x)-1)]
    jump=min(b-a for a,b in zip(m,m[1:]))
    assert jump>0
    origin=x.index(F(0))
    assert m[origin-1]<0<m[origin]
    def score(t):
        j=max(0,min(len(m)-1,bisect_right(x,t)-1))
        return weight*t*t+y[j]+(t-x[j])*m[j]
    assert all(score(t)==v for t,v in flat+extra)
    def root(c,sign,q):
        a=F(0);b=F(1)
        while score(sign*b)<q:b*=2
        for _ in range(65):
            mid=(a+b)/2
            if score(sign*mid)>q:b=mid
            else:a=mid
        return c+sign*((a+b)/2)
    answers=[]
    for name,pairs,c,z in cases:
        d,q=pairs[0]
        sign=-1 if d>0 else 1
        assert q>0 and d!=0 and sign*(z-c)>F(1,500000)
        vals=[]
        for eps in (F(1,1000000),F(2,1000000)):
            lo=score(z-c-eps*sign)
            hi=score(z-c+eps*sign)
            assert lo<hi
            vals.append(not lo<=q<=hi)
        z2=root(c,sign,q)
        answers.append(dict(case=name,original=float(z),convex=float(z2),gap=float(abs(z2-z)),
           over_1=vals[0],over_2=vals[1]))
    return dict(n=len(flat),weight=str(weight),unique=len(allpairs)-1,
                max_quadratic_error=float(max(abs(t*t-v) for t,v in flat)),
                min_slope_increase=float(jump),over_1=sum(v["over_1"] for v in answers),
                over_2=sum(v["over_2"] for v in answers),largest=max(answers,key=lambda t:t["gap"]),
                answers=answers)
if __name__=="__main__":
    data={str(s):assess(s,F(1,20)) for s in [[1],[2],[1,2]]}
    data["official"]=assess([1,2],F(1,20),2)
    data["after_one"]=assess([1,2],F(1,20),1)
    assert data["official"]["over_1"]==0 and data["official"]["largest"]["gap"]<1.e-17
    for k,v in data.items():print(k,{i:x for i,x in v.items() if i!="answers"})
    Path("convex.json").write_bytes((json.dumps(data,indent=1)+chr(10)).encode("utf8"))
