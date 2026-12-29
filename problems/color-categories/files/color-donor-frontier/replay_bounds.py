"""Replay all six rational bounds from CSV and enumerate possible losses."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
from audit import read,constraints
from inputs import save


def evaluate(out):
    lang=read(out,"languages")
    proof=read(out,"bounds")
    results=[]
    for row in read(out,"frontier"):
        group=row["region"]
        n,k=int(row["n"]),int(row["minimum"])
        data=[z for z in lang if z["domain"]=="all" and z["region"]==group]
        H,=[z for z in read(out,"regions") if z["domain"]=="all" and z["region"]==group]
        a,b,c=[F(H[key]) for key in ("h11","h12","h22")]
        assert a>0 and a*c-b*b>0
        X={z["code"]:(F(z["v1"]),F(z["v2"])) for z in data}
        names={z["code"]:z["language"] for z in data}
        assert len(X)==n
        # Verify no smaller hitting set without using the branch recursion.
        required=constraints(list(X.values()))
        def compatible(size):
            for subset in combinations(range(n),size):
                mask=sum(2**j for j in subset)
                if all(mask&r for r in required):
                    yield "/".join(data[j]["code"] for j in subset)
        assert not list(compatible(k-1))
        cases=[t for t in proof if t["region"]==group]
        assert set(compatible(k))=={t["excluded"] for t in cases}
        best=None
        for t in cases:
            x,y=F(t["x"]),F(t["y"])
            w=[x+F(1,3),y+F(1,3),F(1,3)-x-y]
            assert min(w)>=0
            q=a*x*x+2*b*x*y+c*y*y
            values={i:2*(u*x+v*y)-q for i,(u,v) in X.items()}
            assert "/".join(i for i in X if values[i]<0)==t["excluded"]
            obj=sum(values.values())/n
            # With positive multipliers these ties make the primal and
            # augmented objectives equal. The latter is stationary here.
            weights={i:F(1,n) for i in X}
            ids=t["active"].split("/")
            L=list(map(F,t["multipliers"].split("|")))
            assert len(ids)==len(L)==2 and min(L)>0
            for i,u in zip(ids,L):
                assert values[i]==0
                weights[i]+=u
            assert sum(weights[i]*(u-a*x-b*y) for i,(u,v) in X.items())==0
            assert sum(weights[i]*(v-b*x-c*y) for i,(u,v) in X.items())==0
            assert obj==F(t["lower"])==F(t["upper"])>0
            if best is None or best[0]<obj:
                best=obj,w,values
        obj,w,values=best
        assert w==[F(row[key]) for key in ("first","second","third")]
        for i,val in values.items():
            results.append(dict(region=group,code=i,language=names[i],gain=str(val),
                                decimal=float(val),sign=int(val>0)-int(val<0)))
    save(out,"attained",results)
    print("Certified gains",float(sum(F(r["gain"]) for r in results)/len(results)),
          "counts",[(k,sum(r["sign"]==k for r in results)) for k in (-1,0,1)])


if __name__=="__main__":
    evaluate(Path(sys.argv[1]))
