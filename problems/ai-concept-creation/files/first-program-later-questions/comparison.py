"""Prespecified comparisons on the six authors, never on individual windows as units."""
from itertools import combinations
from pathlib import Path
import json,numpy as np
TAGS=tuple("X"+str(j) for j in range(1,7))

def test(labels,rates,ns):
    assert len(labels)==6 and labels.count("T")==labels.count("G")==3
    x=np.asarray(rates)
    assert x.shape==(6,2,2)
    assert np.isfinite(x).all()
    t=np.array([l=="T" for l in labels])
    evolution=x[:,:,1]-x[:,:,0]
    delta=evolution[t].mean(0)-evolution[~t].mean(0)
    def stat(u):
        return float(evolution[u].mean()-evolution[~u].mean())
    all_stats=[]
    for group in combinations(range(6),3):
        trial=np.zeros(6,dtype=bool)
        trial[list(group)]=True
        all_stats.append(stat(trial))
    tail=sum(int(s>=stat(t)-1.e-12) for s in all_stats)
    big=np.all(x[:,:,0]<=.25,axis=1)&np.all(x[:,:,1]>=.75,axis=1)
    valid=bool(min(ns)>=8)
    ok=bool(all(delta>0) and delta.mean()>=.2 and tail<=1 and int(big[t].sum())>=2) if valid else None
    return dict(labels=labels,n=ns,rates=x.tolist(),periods=delta.tolist(),average=stat(t),
                permutations=all_stats,tail=tail,p=tail/20.,large_T=int(big[t].sum()),large_G=int(big[~t].sum()),pass_numeric=ok)

def summarise(periods):
    arms=json.loads(Path("draw.json").read_bytes())["roles"]
    results={}
    for z in TAGS:
        results[z]={}
        for p in periods:
            raw=json.loads(Path(p+"-"+z+".json").read_bytes())
            results[z][p]={v:obj["report"] for v,obj in raw.items()}
    labels=[arms[z] for z in TAGS]
    out=dict(roles=arms,reports=results)
    def rates(bank):
        return [[[results[z][p][v][bank]/results[z][p][v]["pr"] for v in ("3","4")]
                    for p in periods] for z in TAGS]
    if len(periods)==2:
        n=[results[TAGS[0]][p]["4"]["n"] for p in periods]
        if min(n)==0:
            out["incomplete"]=True
            return out
        for p,count in zip(periods,n):
            assert all(r["pr"]==r["n"]==count for vals in results.values() for r in vals[p].values())
        out["primary"]=test(labels,rates("blind"),n)
        out["known_diagnostic"]=test(labels,rates("seen"),n)
        def joint(rec):
            best=min(rec[k] for k in ("alternative","recent","last","median","clock"))
            return best>0 and rec["main"]<=.9*best and rec["seen"]>=.75*rec["pr"]
        out["empirical"]={z:all(joint(results[z][p]["4"]) for p in periods) for z in TAGS}
    return out

if __name__=="__main__":
    import sys
    if sys.argv[1]=="test":
        labs=["T"]*3+["G"]*3
        cases=[[[0,1],[0,1]]]*3+[[[0,0],[0,0]]]*3
        for r,answer in ((cases,True),(cases[::-1],False),(cases[:1]*6,False)):
            o=test(labs,r,[12,12])
            assert o["pass_numeric"]==answer
        assert test(labs,cases,[12,7])["pass_numeric"] is None
        print("four controls passed")
    else:
        assert sys.argv[1] in ("D2","U2")
        out=summarise(("D2",) if sys.argv[1]=="D2" else ("D2","U2"))
        Path("results-"+sys.argv[1]+".json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")
        print({k:v for k,v in out.items() if k!="reports"})
