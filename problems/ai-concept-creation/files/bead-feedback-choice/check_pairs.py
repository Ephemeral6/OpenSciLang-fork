"""Separate implementation for the observed sample. Python 3.12, standard library.
Obtain chosen.json from bead-random-retake/verify.py first. No model code.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
import math
from pathlib import Path
import statistics

ABC="ABC"
WORDS=tuple("".join(s) for s in product(ABC,repeat=8))


def read(f):
    return json.loads(Path(f).read_bytes())


def label(word, table):
    d,*rows=table
    n=len(rows[0])
    assert 1<=n<=8 and d in "LR" and len(d)==1
    transition={k:tuple(map(int,r)) for k,r in zip(ABC,rows,strict=True)}
    assert all(len(r)==n and max(r)<n for r in transition.values())
    out=[]
    for start in range(n):
        i=start
        for step in word[::1 if d=="L" else -1]:
            i=transition[step][i]
        out.append(i)
    return tuple(out)


def mass(signatures):
    # Count the diagonal once and each unordered unequal pair twice.
    return sum(n+2*math.comb(n,2) for n in Counter(signatures).values())


def audit_item(w, prior):
    assert w["moves"]==prior["world"]["moves"] and w["old"]==prior["old"]
    base,cc=prior["base"],prior["group"]
    assert mass(cc)==w["floor"] and mass(base)==w["before"]
    n=len(w["menu"])
    gains={():0}
    paths={}
    legal=set()
    single={}
    for i,card in enumerate(w["menu"],1):
        t=card["table"]
        valid=all(label(a,t)==label(b,t) for a,b in w["moves"])
        assert valid==(card["error"] is None)
        lab=[label(s,t) for s in WORDS]
        paths[i]=lab
        if valid:
            legal.add(i)
            component={}
            for u,a,b in zip(cc,base,lab,strict=True):
                assert component.setdefault(u,(a,b))==(a,b)
        single[i]=mass(base)-mass(zip(base,lab,strict=True))
        assert single[i]==card["raw"]
        gains[i,]=single[i] if valid else 0
    uniform=0
    for i,j in combinations(paths,2):
        v=w["before"]-mass(zip(base,paths[i],paths[j],strict=True))
        assert w["pairs"][i-1][j-1]==v==w["pairs"][j-1][i-1]
        gains[i,j]=v if {i,j}<=legal else 0
        uniform+=gains[i,j]
    assert uniform==w["uniform_total"]
    assert max(gains.values())<=w["before"]-w["floor"]
    top=sorted(single,key=lambda i:(-single[i],i))
    assert w["select"]["raw"]==top[:2]
    assert w["select"]["screened"]==[i for i in top if i in legal][:2]
    assert max(gains.values())==gains[tuple(sorted(w["select"]["oracle"]))]
    return gains,legal


def confirm(cache, menus_only):
    chosen=read(Path(cache)/"chosen.json")
    menus=read("menus.json")
    counts=Counter()
    memo={}
    for block in menus.values():
        for w in block:
            memo[w["id"]]=audit_item(w,chosen[w["id"]])
            n=len(w["menu"])
            counts.update(tables=n,legal=len(memo[w["id"]][1]),pairs=math.comb(n,2))
    assert len(memo)==32
    if menus_only:
        print(dict(counts))
        return
    sessions=read("sessions.json")
    ref=read("ratings.json")
    scores={}
    for j in range(1,9):
        for i,arm in enumerate(sessions[f"M{j}-draw"]["arms"],1):
            s=f"M{j}s{i}"
            assert ref["trials"][s]["arm"]==arm
            for turn in (1,2):
                a=json.loads(sessions[f"{s}_{turn}"]["answer"])
                r=ref["trials"][s]["attempts"][turn-1]
                assert r["calls"]==a["cells"]==0
                vals=[]
                for w,p,row in zip(menus[f"R{j}"],a["pick"],r["rows"],strict=True):
                    gains,legal=memo[w["id"]]
                    key=tuple(sorted(p))
                    status="empty" if not p else "valid" if set(p)<=legal else "invalid"
                    assert [gains[key],w["before"],status]==row
                    vals.append(Fraction(*row[:2]))
                    counts["choices"]+=1
                scores[j,arm,turn]=statistics.mean(vals)
                assert r["mean"]==float(scores[j,arm,turn])
    # Flipping a subset changes the sum by -2 times the subset sum.
    for k in ("V","Q"):
        d=[scores[j,"VQ",2]-scores[j,k,2] for j in range(1,9)]
        hit=sum(sum(sub)<=0 for n in range(9) for sub in combinations(d,n))
        item=ref["comparisons"]["VQ-"+k]
        assert (item["at_least"],item["den"],item["gap"])==(hit,256,float(statistics.mean(d)))
        counts["tails"]+=1
    print(dict(counts))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",default="cache")
    p.add_argument("--menus-only",action="store_true")
    confirm(**vars(p.parse_args()))
