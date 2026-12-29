"""Independent full-parent and short-word checks for all 167 eligible triples."""
import argparse
from collections import Counter
from pathlib import Path
import sys,json
from statistics import mean
from fractions import Fraction
from screen import read


def pairs(old,mapping):
    groups=Counter(zip(old,mapping,strict=True))
    return sum(i*i for i in groups.values())


def check(pilot,cache):
    sys.path.insert(0,str(pilot))
    from loom import labels,conflict
    from cache_worlds import get
    earlier=[json.loads(s) for s in Path("fresh.jsonl").read_bytes().splitlines() if json.loads(s)["eligible"]]
    new=[json.loads(s) for s in Path("external.jsonl").read_bytes().splitlines() if json.loads(s)["eligible"]]
    reference=read("short.json")
    for name,subset in (("development",earlier[:40]),("remaining",earlier[40:]),("new",new)):
        rows=reference[name]
        loss=[]
        counts=Counter()
        tag="cards" if name=="development" else name
        stream=get(cache,tag,[x["world"] for x in subset])
        for i,(case,(w,base,cc,_),saved) in enumerate(zip(subset,stream,rows["cases"],strict=True),1):
            q=case["triple"]
            tables=[q[k] for k in ("anchor","redundant","better")]
            assert all(conflict(w,t) is None for t in tables)
            a,b,c=[labels(4,t) for t in tables]
            x,y=pairs(a,b),pairs(a,c)
            assert (saved["id"],saved["redundant_left"],saved["better_left"])==(case["id"],x,y)
            assert sum(n**2 for n in Counter(base).values())==case["before"]
            assert sum(n**2 for n in Counter(cc).values())==case["truth"]
            a,b,c=[labels(8,t) for t in tables]
            assert all(pairs(base,m)==q["after"] for m in (a,b,c))
            fixed=list(zip(base,a,strict=True))
            assert pairs(fixed,b)==q["after"] and pairs(fixed,c)==q["joint"]
            assert saved["gain"]==q["after"]-q["joint"] and 100*saved["gain"]>=3*case["before"]
            decision="right" if x>y else "wrong" if x<y else "tie"
            counts[decision]+=1
            assert decision==saved["decision"]
            if decision!="right":
                print("exception",saved["id"],x,y,q["after"],q["joint"],flush=True)
            loss.append(Fraction(saved["gain"],case["before"])*dict(right=0,wrong=1,tie=Fraction(1,2))[decision])
            if i%10==0:
                print("checked",name,i,flush=True)
        assert counts==rows["counts"] and float(mean(loss))==rows["mean_loss"]
        assert (counts["right"]+counts["tie"]/2)/len(subset)==rows["accuracy"]
        print("complete",name,dict(counts),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    p.add_argument("--cache",type=Path,default=Path("cache"))
    check(**vars(p.parse_args()))
