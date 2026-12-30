"""Second computation of the numerical responses and the strict-convexity example.
Uses only Python's standard library and the archived tables."""
import csv,itertools,json,hashlib
from fractions import Fraction as F
from pathlib import Path

def get(k):return json.loads(Path(k+".json").read_bytes(),parse_float=F)
def rows(p):
    with Path(p).open("r",encoding="utf-8-sig") as f:
        return [[F(q) for q in r] for r in csv.reader(f) if r]
def proof():
    # Use the lower polygonal chain after removing the shared quadratic term.
    nodes=[(F(0),F(0))]
    roots=[]
    for s in (1,2):
        table=rows("panel%d.csv"%s)
        truth=rows("truth%d.csv"%s)
        for i,(meta,(j,z)) in enumerate(zip(get("cases"+str(s)),truth,strict=True)):
            c=F(meta["prediction"])/meta["scale"]
            for row in table[i*17:(i+1)*17]:
                nodes.append((row[0]-c,row[int(j)]))
            roots.append((z-c,table[i*17][int(j)]))
    def hull(extra):
        pairs=sorted(nodes+extra)
        shape=[(x,y-x*x/20) for x,y in pairs]
        assert len(shape)==len(set(x for x,v in shape))
        for (a,f),(b,g),(c,h) in zip(shape,shape[1:],shape[2:]):
            assert (h-g)*(b-a)>(g-f)*(c-b)
        ix=shape.index((0,0))
        assert shape[ix-1][1]>0 and shape[ix+1][1]>0
        return shape
    def test(shape,root,tolerance):
        x,y=root
        def diff(v):
            i=next((i for i,(u,_) in enumerate(shape) if u>v),len(shape)-1)
            i=max(1,i)
            lo,a=shape[i-1];hi,b=shape[i]
            return (hi-lo)*(v*v/20-y)+a*(hi-v)+b*(v-lo)
        assert abs(x)>tolerance
        return diff(x-tolerance)*diff(x+tolerance)>0
    out=[]
    for reveal in (0,36,72):
        shape=hull(roots[:reveal])
        total=[sum(test(shape,v,F(q,10**6)) for v in roots) for q in [1,2]]
        out.append(total)
        rec=get("convex")[{0:"[1, 2]",36:"after_one",72:"official"}[reveal]]
        assert total==[rec["over_1"],rec["over_2"]]
    return out
def grade():
    results=get("results")
    answers=get("observations")
    totals={}
    for who,batches in results["data"].items():
        totals[who]=[]
        for s,result in enumerate(batches,1):
            full="answer%d.csv"%s
            r=rows("locked/"+who+"/"+str(s)+"/"+full)
            act=rows("truth%d.csv"%s)
            assert len(act)==len(r)
            misses=[i+1 for i,((j,u),(k,v)) in enumerate(zip(r,act,strict=True)) if j!=k or abs(u-v)>F(1,10**6)]
            assert misses==result["missed"] and len(act)-len(misses)==result["hits"]
            key=who+"/"+str(s)+"/"+full
            assert answers[key].encode("utf8")==Path("locked",key).read_bytes()
            totals[who].append(F(result["hits"],len(act)))
    def gap(arm):
        return sum((z[2]-z[1])*(1 if t in arm else -1) for t,z in totals.items())/3
    expected=gap(results["T"])
    scores=[gap(q) for q in itertools.combinations(totals,3)]
    assert sum(x>=expected for x in scores)==results["tail"] and abs(results["difference"]-expected)<F(1,10**12)
    return dict(n=sum(len(x) for x in totals.values()),gap=str(expected),tail=results["tail"],
                per_round=[sum(get("results")["data"][t][s]["hits"] for t in totals) for s in range(3)])
if __name__=="__main__":
    out={"incompatible":proof()}
    if Path("results.json").exists():
        out.update(grade())
        Path("audit.json").write_bytes((json.dumps(out,indent=1)+chr(10)).encode("ascii"))
    print(out)
