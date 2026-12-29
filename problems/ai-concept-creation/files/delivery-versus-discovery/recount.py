"""Independent estimand check of the released table behind PR 1551.
Read only the public JSON and prompt text. No supplied program is run.
"""
from pathlib import Path
from itertools import product
from collections import Counter
import argparse
import json
import hashlib
import re


def recount(folder):
    path=folder/"g4a_p11_manifest_5w.json"
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="f37797075c6ab0238b31c98b36901c6bfba88965f8d91c85fc0fb3375568ea5b"
    worlds=json.loads(raw)["worlds"]
    results=[json.loads(s) for s in (folder/"g4a_p11_results.jsonl").read_bytes().splitlines()]
    assert len(worlds)==5 and len(results)==64
    keys=set()
    score={}
    attempts=Counter()
    recovered=Counter()
    timeouts=Counter()
    for w in worlds:
        codec={k:{w["vocab"][k.upper()][idx]:i for i,idx in enumerate(v)}
               for k,v in w["secret_perms"].items()}
        def answer(u,v,m):
            x,y,z=codec["u"][u],codec["v"][v],codec["w"][m]+1
            b=((x*x+y)*z+z*z*z)%11
            return next(s for s,n in codec["y"].items() if b==n)
        free=w["prompts"]["T0_free"]
        shown=re.findall(r"\(([A-Z]{3}), ([A-Z]{3}), ([A-Z]{3})\) -> ([A-Z]{3})",free)
        test=re.findall(r"\(([A-Z]{3}), ([A-Z]{3}), ([A-Z]{3})\) -> \?",free)
        assert len(shown)==45 and len(test)==8
        assert all(answer(u,v,m)==a for u,v,m,a in shown)
        assert [answer(*q) for q in test]==w["gold"]["composite"]
    for r in results:
        w=worlds[r["world_id"]-1]
        assert w["world_id"]==r["world_id"]
        cond=r["cond"]
        text=w["prompts"][cond]
        assert hashlib.sha256(text.encode()).hexdigest()==r["prompt_sha256"]
        assert w["gold"]["composite"]==r["gold"] and r["n"]==8
        pair=r["world_id"],r["model"]
        key=pair+(cond,)
        assert key not in keys
        keys.add(key)
        if r["status"]=="timeout":
            assert not r["preds"] and r["elapsed_s"]==660
        else:
            assert r["status"]=="ok" and len(r["preds"])==8
        hit=sum(a==b for a,b in zip(r["preds"],r["gold"]))
        assert hit==r["correct"]
        score[key]=hit
        for part in ("all","high" if "(High)" in r["model"] else "low"):
            attempts[part,cond]+=1
            recovered[part,cond]+=hit
            timeouts[part,cond]+=r["status"]=="timeout"
    arms=("T0_free","T1_cue","T3_direct_teach","C_flawed_hint")
    for part in ("all","high","low"):
        for arm in arms:
            n=attempts[part,arm]
            z=timeouts[part,arm]
            print(part,arm,"completed",n-z,"of",n,"correct",recovered[part,arm],"of",8*n)
        u,v=(part,arms[2]),(part,arms[0])
        observed=recovered[u]-recovered[v]
        limits=[observed-8*timeouts[v],observed+8*timeouts[u]]
        print(part,"T3 minus T0",observed,"bounds",limits,"denominator",8*attempts[v])
    by_world=[sum(y*(1 if c==arms[2] else -1) for (k,m,c),y in score.items()
                  if k==i and c in (arms[0],arms[2])) for i in range(1,5)]
    num=sum(abs(sum(a*b for a,b in zip(signs,by_world)))>=abs(sum(by_world))
            for signs in product((-1,1),repeat=4))
    print("fixed-budget paired differences /32",by_world,"absolute tail",num,"/16")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path,nargs="?",default=Path("../named-models-teaching-gap"))
    recount(p.parse_args().folder)
