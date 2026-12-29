"""Construct a four-arm, two-setting comparison from the public three-call grammar."""
import argparse
import hashlib
from pathlib import Path
import json
import random
import secrets
import sys

ARMS=("L0","L3","M0","M3")


def derive(base,task_seed,assignment_seed):
    sys.path.insert(0,str(base))
    import three
    generated=three.construct(task_seed,0)
    seq=random.Random(assignment_seed)
    for t in generated["tasks"]:
        order=list(ARMS)
        seq.shuffle(order)
        t["arms"]=order
        t["effort"]=["low" if a[0]=="L" else "medium" for a in order]
        p=t["prompts"]
        p["second"]={a:p["second"]["T"+a[1]] for a in ARMS}
        assert p["second"]["L0"]==p["second"]["M0"]
        assert p["second"]["L3"]==p["second"]["M3"]
    generated["allocation_seed"]=assignment_seed
    return three.canonical(generated)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("mode",choices=("new","check"))
    ap.add_argument("file",type=Path,nargs="?",default=Path("effort.json"))
    ap.add_argument("--base",type=Path,default=Path("../two-call-field-test"))
    opts=ap.parse_args()
    if opts.mode=="new":
        data=derive(opts.base,secrets.randbits(128),secrets.randbits(128))
        with opts.file.open("xb") as f:
            f.write(data)
    else:
        data=opts.file.read_bytes()
        v=json.loads(data)
        assert data==derive(opts.base,v["task_seed"],v["allocation_seed"])
    v=json.loads(data)
    print(json.dumps(dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),
            blocks=len(v["tasks"]),skipped=len(v["skipped"]),
            lengths=[r["prompts"]["lengths"] for r in v["tasks"]])))


if __name__=="__main__":
    main()
