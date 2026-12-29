"""Independent count and exploratory shorter-word controls. Python 3.12.
Call after regenerating the shared parent partitions with build.py check.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from statistics import mean
import sys

from screen import read


def mass(xs):
    return sum(n*(n-1)+n for n in Counter(xs).values())


def inspect(cache,pilot):
    sys.path.insert(0,str(pilot))
    from loom import conflict,labels,words
    cards=read("cards.json")["cards"]
    ref=read("ratings.json")
    logs=read("sessions.json")
    m={i:Counter() for i in range(1,9)}
    results={}
    correct=Counter()
    digits=Counter()
    traces=Counter()
    def pick(x,y,t):
        return "tie" if x==y else "right" if ("A" if x<y else "B")==t else "wrong"
    for j,t in enumerate(cards,1):
        parent=read(cache/f"cards-{j}.json")
        base=parent["base"]
        assert parent["world"]["moves"]==t["moves"]
        trio=[t["anchor"]]+t["options"]
        assert all(conflict(parent["world"],c) is None for c in trio)
        target=t["winner"]
        for k in range(1,9):
            a,b,c=[labels(k,table) for table in trio]
            i,h=[mass(zip(a,z)) for z in (b,c)]
            m[k][pick(i,h,target)]+=1
            m[k]["identical_redundant"]+=int(mass(zip(a,b if target=="B" else c))==mass(a))
            m[k]["identical_better"]+=int(mass(zip(a,b if target=="A" else c))==mass(a))
            m[k]["first_tie_break_correct"]+=("A" if i<=h else "B")==target
        assert mass(base)==t["parent"]
        assert all(mass(zip(base,g))==t["after"] for g in (a,b,c))
        joint=[mass(zip(base,a,x)) for x in (b,c)]
        assert min(joint)==t["joint"]<max(joint)==t["after"]
        assert "AB"[joint.index(min(joint))]==target
        useful=(b if target=="A" else c)
        for k,v in enumerate(t["state_hits"]):
            assert t["after"]-mass((o,u,f[k]) for o,u,f in zip(base,a,useful))==v
        block=(j-1)//4+1
        pos=(j-1)%4
        draw=logs[f"J{block}-draw"]
        for slot,arm in enumerate(draw["arms"],1):
            z=t["evidence"][arm]
            u,v=[words(8).index(s) for s in z["words"]]
            assert base[u]==base[v] and a[u]==a[v]
            assert (parent["group"][u]==parent["group"][v])==z["same_component"]
            assert (useful[u]!=useful[v])==(arm=="W")
            code="".join(str(p[l][z["start"]]) for p in (b,c) for l in (u,v))
            assert code==z["digits"]
            name=f"J{block}s{slot}"
            for turn in (1,2):
                body=json.loads(logs[f"{name}_{turn}"]["answer"])
                r=ref["sessions"][name]["stages"][turn-1]["items"][pos]
                win=body["choice"][pos]==target
                assert win==r["best"] and r["chosen"]==body["choice"][pos]
                assert r["total"]==t["parent"]-(t["joint"] if win else t["after"])
                correct[arm,turn]+=win
                if turn==2:
                    guess=body["digits"][pos]
                    assert r["trace_exact"]==(guess==code)
                    results.setdefault((block,arm),[]).append(win)
                    traces[arm]+=guess==code
                    digits[arm]+=sum(x==y for x,y in zip(guess,code,strict=True))
    for arm in ("W","N"):
        first,last=ref["arms"][arm]
        assert (correct[arm,1],correct[arm,2])==(first["right"],last["right"])
        assert (traces[arm],digits[arm])==(last["exact_traces"],last["correct_digits"])
    diff=[sum(results[j,"W"])-sum(results[j,"N"]) for j in range(1,11)]
    assert diff==ref["contrast"]["differences"]
    assert sum(sum(u)<=0 for n in range(11) for u in combinations(diff,n))==ref["contrast"]["tail"]
    print("All 40 triples, 80 reports, 160 decisions and exact tail agree.")
    print("Post hoc. Ignore rules and parent. Choose the option leaving fewer pairs with the anchor.")
    for k,row in m.items():
        print(k,dict(row),"expected fraction under fair ties",(row["right"]+0.5*row["tie"])/40)


def previous(retest,pilot):
    sys.path.insert(0,str(pilot))
    from loom import setup,labels
    from screen import old_pool
    worlds=old_pool(retest)
    data=[json.loads(x) for x in Path("prev.jsonl").read_bytes().splitlines()]
    assert list(worlds)==[x["id"] for x in data]
    strongest=max((Fraction(z["single_left"]-z["pair_left"],d["before"]),d["id"],j)
                 for d in data for j,z in enumerate(d["ties"]))
    row=next(d for d in data if d["id"]==strongest[1])
    item=row["ties"][strongest[2]]
    base,cc,_=setup(worlds[row["id"]])
    assert mass(base)==row["before"] and mass(cc)==row["truth"]
    a,b=[labels(8,item[k][0]) for k in ("a","b")]
    assert mass(zip(base,a))==mass(zip(base,b))==item["single_left"]
    assert mass(zip(base,a,b))==item["pair_left"]
    print("Development screen",len(data),"worlds with useful ties",sum(bool(w["ties"]) for w in data))
    print("Best",strongest,row["before"],item)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=Path("cache"))
    p.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    p.add_argument("--retest",type=Path,default=Path("../bead-random-retake"))
    args=p.parse_args()
    inspect(args.cache,args.pilot)
    previous(args.retest,args.pilot)
