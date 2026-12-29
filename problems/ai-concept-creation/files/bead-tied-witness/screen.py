"""Make the finite collision screen and deterministically select the new cases.
Use Python 3.12 with the published pilot and retest in sibling directories.
"""
import argparse
import itertools
import json
from pathlib import Path
import random
import subprocess
import sys


def read(p):
    return json.loads(Path(p).read_bytes())


def canonical(w):
    return tuple(sorted(tuple(sorted(pair)) for pair in w["moves"]))


def candidate(row):
    selected=None
    best=(0,0)
    for t in row["ties"]:
        delta=t["single_left"]-t["pair_left"]
        key=delta,-t["single_left"]
        if key<=best or delta*100<3*row["before"]:
            continue
        option=next(((a,b,c) for a,b in itertools.permutations(t["a"],2)
                     for c in t["b"] if b[0]==c[0]),None)
        if option is not None:
            selected=dict(anchor=option[0],redundant=option[1],better=option[2],
                        after=t["single_left"],joint=t["pair_left"])
            best=key
    return selected


def run(exe,batch):
    text="".join(" ".join([key]+[s for pair in w["moves"] for s in pair])+"\n"
                 for key,w in batch.items())
    output=subprocess.check_output([str(Path(exe).resolve())],input=text.encode("ascii"))
    data=[json.loads(s) for s in output.splitlines()]
    assert [r["id"] for r in data]==list(batch)
    return data


def old_pool(retest):
    text=(retest/"screen.jsonl").read_text(encoding="utf8")
    data=[json.loads(s) for s in text.splitlines()]
    assert len(data)==96
    return {r["four"]["id"]:r["world"] for r in data}


def screen(exe,pilot,retest,batches,dev):
    sys.path.insert(0,str(pilot))
    from loom import generate
    history=old_pool(retest)
    if dev:
        for row in run(exe,history):
            print(json.dumps(row,separators=(",",":")))
        return
    seen={canonical(w) for w in history.values()}
    seen.update(canonical(w) for i in range(1,5) for w in generate(81300+i))
    seen.update(canonical(w) for batch in read(pilot/"held.json").values() for w in batch)
    selected=0
    for b in range(batches):
        draws=generate(4913841,size=(b+1)*768)
        batch={f"S{j+1}":w for j,w in enumerate(draws) if j>=b*768}
        for row in run(exe,batch):
            w=batch[row["id"]]
            dup=canonical(w) in seen
            seen.add(canonical(w))
            pick=candidate(row)
            eligible=not dup and pick is not None
            take=eligible and selected<40
            selected+=take
            # Keep all screening decisions and counts, and the first qualifying
            # triple for each world's largest eligible difference.
            rec={k:v for k,v in row.items() if k!="ties"}
            rec.update(world=w,tied_masses=len(row["ties"]),duplicate=dup,
                       eligible=eligible,selected=take,triple=pick)
            print(json.dumps(rec,separators=(",",":")))
        if selected==40:
            assert b+1==batches
            break
    print("selected",selected,file=sys.stderr)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("exe")
    p.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    p.add_argument("--retest",type=Path,default=Path("../bead-random-retake"))
    p.add_argument("--batches",type=int,default=1)
    p.add_argument("--dev",action="store_true")
    screen(**vars(p.parse_args()))
