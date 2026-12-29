"""Fixed short-word proxy. New stream separated from the first trial."""
from collections import Counter
from fractions import Fraction
from itertools import product
import argparse
import json
from pathlib import Path
import sys
from statistics import mean
from screen import canonical,read,run,candidate,old_pool


def path(t,s):
    result=[]
    for q in range(4):
        for c in (s if t[0]=="L" else reversed(s)):
            q=int(t[1+"ABC".index(c)][q])
        result.append(q)
    return tuple(result)


def count_pair(a,b):
    cells=Counter((path(a,s),path(b,s)) for s in product("ABC",repeat=4))
    return sum(n*n for n in cells.values())


def assess(r):
    q=r["triple"]
    others=[q["redundant"],q["better"]]
    assert others[0][0]==others[1][0]
    bad,good=[count_pair(q["anchor"],z) for z in others]
    return dict(id=r["id"],redundant_left=bad,better_left=good,
             decision="right" if good<bad else "wrong" if bad<good else "tie",
             gain=q["after"]-q["joint"],before=r["before"])


def report(rows):
    out=[assess(r) for r in rows]
    stats=Counter(v["decision"] for v in out)
    loss=[Fraction(z["gain"],z["before"])*{"right":0,"wrong":1,"tie":Fraction(1,2)}[z["decision"]]
          for z in out]
    acc=Fraction(2*stats["right"]+stats["tie"],2*len(out))
    return dict(n=len(out),counts=stats,accuracy=float(acc),strong=20*acc>=19,
                mean_loss=float(mean(loss)),max_loss=float(max(loss)),cases=out)


def fresh(exe,pilot,retest):
    sys.path.insert(0,str(pilot))
    from loom import generate
    known={canonical(w) for w in old_pool(retest).values()}
    known.update(canonical(w) for i in range(1,5) for w in generate(81300+i))
    known.update(canonical(w) for g in read(pilot/"held.json").values() for w in g)
    known.update(canonical(w) for w in generate(4913841,size=768))
    batch={f"F{i}":w for i,w in enumerate(generate(15862043,size=768),1)}
    for row in run(exe,batch):
        w=batch[row["id"]]
        dup=canonical(w) in known
        known.add(canonical(w))
        q=candidate(row)
        print(json.dumps(dict(id=row["id"],world=w,before=row["before"],truth=row["truth"],
                   tied_masses=len(row["ties"]),duplicate=dup,eligible=not dup and q is not None,
                   triple=q),separators=(",",":")))


def measure():
    first=[json.loads(s) for s in Path("fresh.jsonl").read_bytes().splitlines()]
    other=[json.loads(s) for s in Path("external.jsonl").read_bytes().splitlines()]
    train=[r for r in first if r["selected"]]
    test=[r for r in first if r["eligible"] and not r["selected"]]
    validation=[r for r in other if r["eligible"]]
    assert len(train)==40 and len(test)==50 and len(other)==len(first)==768
    print(json.dumps(dict(development=report(train),remaining=report(test),
                          new=report(validation),duplicates=sum(v["duplicate"] for v in other)),indent=1))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--exe")
    p.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    p.add_argument("--retest",type=Path,default=Path("../bead-random-retake"))
    opt=p.parse_args()
    if opt.exe:
        fresh(opt.exe,opt.pilot,opt.retest)
    else:
        measure()
