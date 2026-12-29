"""Prospective screen. Requires a compiled twin.cpp and the earlier pilot assets."""
import argparse
from itertools import permutations
import json
from pathlib import Path
import random
import secrets
import subprocess
import sys


def canonical_rules(world):
    def canon(perm,step):
        tr=str.maketrans("ABC","".join(perm))
        return tuple(sorted(tuple(sorted(w[::step].translate(tr) for w in pair))
                            for pair in world["moves"]))
    return min(canon(p,k) for p in permutations("ABC") for k in (1,-1))


def initial(pilot):
    sys.path.insert(0,str(pilot))
    from loom import generate
    held=json.loads((pilot/"held.json").read_bytes())
    past=[w for group in held.values() for w in group]
    for i in range(1,5):
        past.extend(generate(81300+i))
    for seed,n in ((2469113919,96),(4913841,768),(15862043,768)):
        past.extend(generate(seed,size=n))
    return {canonical_rules(w) for w in past}


def build(exe,pilot,seed):
    seen=initial(pilot)
    from loom import generate
    rounds=0
    picked=0
    rows=[]
    while picked<40:
        rounds+=1
        pool=generate(seed,size=rounds*512)[-512:]
        start=len(rows)
        text="".join("X"+str(i)+" "+" ".join(c for p in w["moves"] for c in p)+"\n"
                     for i,w in enumerate(pool,start+1))
        output=subprocess.check_output([str(exe.resolve())],input=text.encode("ascii"))
        for j,(w,line) in enumerate(zip(pool,output.splitlines(),strict=True),start+1):
            data=json.loads(line)
            assert data["id"]=="X"+str(j)
            key=canonical_rules(w)
            duplicate=key in seen
            seen.add(key)
            candidate=data["equal"]
            eligible=bool(not duplicate and candidate and 100*candidate["delta"]>=3*data["before"])
            chosen=eligible and picked<40
            picked+=chosen
            rows.append(dict(**data,world=w,duplicate=duplicate,eligible=eligible,picked=chosen))
        print("worlds",len(rows),"selected",picked,flush=True)
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("exe",type=Path)
    parser.add_argument("--pilot",type=Path,default=Path("../bead-lesson-pilot"))
    parser.add_argument("--target",type=Path,default=Path("pool.json"))
    parser.add_argument("--check",type=Path)
    args=parser.parse_args()
    if args.check:
        obj=json.loads(args.check.read_bytes())
        assert build(args.exe,args.pilot,obj["task_seed"])==obj["rows"]
        print("Regenerated all world screens.")
    else:
        assert not args.target.exists()
        seed,allocation=secrets.randbits(128),secrets.randbits(128)
        result=build(args.exe,args.pilot,seed)
        with args.target.open("x",encoding="ascii") as f:
            json.dump(dict(task_seed=seed,assignment_seed=allocation,rows=result),f,separators=(",",":"))
