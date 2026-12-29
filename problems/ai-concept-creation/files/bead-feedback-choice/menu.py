"""Construct candidate menus from the two-turn retest, without solver code."""
import argparse
import itertools
import json
import random
import sys
from collections import Counter
from pathlib import Path


def read(p):
    return json.loads(p.read_text(encoding="utf-8"))


def score(world, choice):
    """Return integer additional count and status for a list of table IDs."""
    if (type(choice)!=list or len(choice)>2 or
            any(type(i)!=int or not 1<=i<=len(world["menu"]) for i in choice)
            or len(set(choice))!=len(choice)):
        return 0, "format"
    if not choice:
        return 0,"empty"
    if any(world["menu"][i-1]["error"] for i in choice):
        return 0,"invalid"
    if len(choice)==1:
        return world["menu"][choice[0]-1]["raw"], "valid"
    return world["pairs"][choice[0]-1][choice[1]-1],"valid"


def construct(pilot, retest, cache):
    sys.path.insert(0,str(pilot))
    from loom import conflict, refine, labels, mass
    from referee import session
    rng=random.Random(691117)
    sheets=read(retest/"selection.json")["sheets"]
    previous=read(retest/"sessions.json")
    chosen=read(cache/"chosen.json")
    decks={}
    for block, ids in sheets.items():
        sheet=[]
        for pos,key in enumerate(ids):
            row=chosen[key]
            w=row["world"]
            old=row["base"]
            m=mass(old)
            assert m==row["reference"]["before"]
            candidates=[]
            for slot in range(1,5):
                for turn in (1,2):
                    answer=previous[f"{block}s{slot}_{turn}"]["answer"]
                    _,worlds=session(answer)
                    for table in worlds[pos]:
                        if table not in candidates:
                            candidates.append(table)
            rng.shuffle(candidates)
            items=[]
            cuts=[]
            for table in candidates:
                cut=refine(old,labels(w["n"],table))
                error=conflict(w,table)
                if not error:
                    assert mass(refine(cut,row["group"]))==mass(row["group"])
                items.append({"table":table,"error":error,"raw":m-mass(cut)})
                cuts.append(cut)
            n=len(items)
            assert 2<=n<=16
            pairs=[[0]*n for _ in range(n)]
            for a,b in itertools.combinations(range(n),2):
                cells=Counter(zip(cuts[a],cuts[b]))
                gain=m-sum(k*k for k in cells.values())
                pairs[a][b]=pairs[b][a]=gain
            deck={"id":key, "moves":w["moves"], "old":row["old"],
                  "before":m,"floor":row["reference"]["floor"],"menu":items,"pairs":pairs}
            options=[list(c) for k in range(3) for c in itertools.combinations(range(1,n+1),k)]
            best=max(options,key=lambda c:score(deck,c)[0])
            ranked=sorted(range(1,n+1),key=lambda i:-items[i-1]["raw"])
            best_valid=[i for i in ranked if not items[i-1]["error"]][:2]
            deck["select"]={"oracle":best,"raw":ranked[:2],"screened":best_valid}
            deck["uniform_total"]=sum(score(deck,c)[0] for c in options if len(c)==2)
            assert score(deck,best)[0] <= m-deck["floor"]
            sheet.append(deck)
        decks[block]=sheet
    return decks


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    parser.add_argument("--retest",type=Path,default=Path("../bead-random-retake"))
    parser.add_argument("--cache",type=Path,default=Path("cache"))
    print(json.dumps(construct(**vars(parser.parse_args())),separators=(",",":")))
