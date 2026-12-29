"""Recompute old partitions, legal ties, evidence probabilities and prompts.
No participant program is executed. Uses the original two/three-state parent.
"""
import argparse
from bisect import bisect_right
from collections import Counter,defaultdict
from itertools import accumulate,permutations
import json
from pathlib import Path
import random
import secrets
import sys

from screen import read


def renamed(rng,t):
    p=rng.sample(range(4),4)
    result=[t[0]]
    for line in t[1:]:
        q=[0]*4
        for i in range(4):
            q[p[i]]=p[int(line[i])]
        result.append("".join(map(str,q)))
    return result


def representative(t):
    def form(p):
        res=t[0]
        for row in t[1:]:
            got=[""]*4
            for j in range(4):
                got[p[j]]=str(p[int(row[j])])
            res+="".join(got)
        return res
    return min(map(form,permutations(range(4))))


def mass(ids):
    return sum(n*n for n in Counter(ids).values())


def draw(rng,classes,words,labels,mode):
    bins=defaultdict(list)
    for i,c in enumerate(classes):
        bins[c].append(i)
    cells=list(bins.values())
    totals=list(accumulate(len(c)**2 for c in cells))
    tries=0
    while True:
        tries+=1
        cell=cells[bisect_right(totals,rng.randrange(totals[-1]))]
        i,j=rng.choice(cell),rng.choice(cell)
        informative=[k for k in range(4) if labels[i][k]!=labels[j][k]]
        if bool(informative)==(mode=="W"):
            k=rng.choice(informative or list(range(4)))
            return (i,j,k),dict(words=[words[i],words[j]],start=k,attempts=tries)


def realize(row,base,cc,rng):
    from audit import scan,UNIVERSE
    q=row["triple"]
    assert mass(base)==row["before"] and mass(cc)==row["truth"]
    assert row["selected"] and row["eligible"]
    cards=[renamed(rng,q[s]) for s in ("anchor","redundant","better")]
    assert len(set(map(representative,cards)))==3
    assert cards[1][0]==cards[2][0]
    paths=[]
    for t in cards:
        assert all(scan(a,t)==scan(b,t) for a,b in row["world"]["moves"])
        p=[scan(word,t) for word in UNIVERSE]
        by_cc={}
        for c,x in zip(cc,p,strict=True):
            assert by_cc.setdefault(c,x)==x
        assert mass(zip(base,p,strict=True))==q["after"]
        paths.append(p)
    anchor=list(zip(base,paths[0]))
    assert mass(zip(anchor,paths[1]))==q["after"]
    assert mass(zip(anchor,paths[2]))==q["joint"]
    extra=q["after"]-q["joint"]
    assert q["after"]<row["before"] and 100*extra>=3*row["before"]
    # Count each informative ordered pair once for each revealing state.
    state_hits=[q["after"]-mass(zip(anchor,(v[k] for v in paths[2]))) for k in range(4)]
    assert extra<=sum(state_hits)<=4*extra
    order=[1,2] if rng.randrange(2)==0 else [2,1]
    winner="AB"[order.index(2)]
    evidence={}
    for mode in ("W","N"):
        (i,j,k),ev=draw(rng,anchor,UNIVERSE,paths[2],mode)
        answers=[paths[r][i][k]+paths[r][j][k] for r in order]
        ev["digits"]="".join(answers)
        ev["same_component"]=cc[i]==cc[j]
        diffs=[x[0]!=x[1] for x in answers]
        assert all(d==(mode=="W" and a==winner) for d,a in zip(diffs,"AB"))
        evidence[mode]=ev
    return dict(id=row["id"],moves=row["world"]["moves"],parent=row["before"],
                after=q["after"],joint=q["joint"],state_hits=state_hits,
                anchor=cards[0],options=[cards[j] for j in order],
                winner=winner,evidence=evidence)


def build(source,pilot,cache,seed):
    sys.path.insert(0,str(pilot))
    from cache_worlds import get
    rows=[json.loads(s) for s in Path(source).read_bytes().splitlines()]
    chosen=[r for r in rows if r["selected"]]
    assert len(chosen)==40
    rng=random.Random(seed)
    entries=[]
    for row,case in zip(chosen,get(cache,"cards",[r["world"] for r in chosen]),strict=True):
        w,base,cc,stats=case
        assert w==row["world"]
        entries.append(realize(row,base,cc,rng))
        print("checked",len(entries),row["id"],flush=True)
    return dict(seed=seed,cards=entries)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=("create","check"))
    p.add_argument("--source",type=Path,default=Path("fresh.jsonl"))
    p.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    p.add_argument("--cache",type=Path,default=Path("cache"))
    p.add_argument("--data",type=Path,default=Path("cards.json"))
    o=p.parse_args()
    if o.action=="create":
        assert not o.data.exists()
        z=build(o.source,o.pilot,o.cache,secrets.randbits(128))
        with o.data.open("x",encoding="ascii") as f:
            json.dump(z,f,separators=(",",":"))
    else:
        z=read(o.data)
        assert build(o.source,o.pilot,o.cache,z["seed"])==z
        print("All chosen triples and evidence examples agree.")
