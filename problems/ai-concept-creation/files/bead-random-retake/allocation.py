"""Host-side random assignments. Archives already contain the actual draws.

This tool can be used in a working copy for *new* assignments. It creates new
files and refuses overwrites. It does not start any sessions or call a network.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import secrets


def first(block, screen):
    pool = [json.loads(s) for s in screen.read_text(encoding="ascii").splitlines()]
    eligible = [item for item in pool if item["picked"]]
    cases = eligible[(block-1)*4:block*4]
    assert len(cases) == 4 and all(4*o["residual"]["extra"] >= o["residual"]["before"] for o in cases)
    conditions = ["lesson","lesson","ablated","ablated"]
    secrets.SystemRandom().shuffle(conditions)
    return dict(teacher=f"T{(block-1)%4+1}", variants=conditions,
                ids=[o["four"]["id"] for o in cases],
                cards=[dict(world=o["world"],old=o["four"]["budgets"][-1]["tables"]) for o in cases])


def second(block, folder):
    meta = json.loads((folder/f"R{block}-first.json").read_text(encoding="utf-8"))
    variants = meta["variants"]
    files = [folder/f"R{block}s{i}_1.json" for i in range(1,5)]
    assert all(json.loads(f.read_text(encoding="utf-8"))["answer"] for f in files)
    digest = [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]
    flips = [secrets.randbits(1), secrets.randbits(1)]
    slots = [0]*4
    for arm, bit in zip(("lesson","ablated"), flips, strict=True):
        options = [i for i, x in enumerate(variants) if x==arm]
        assert len(options)==2
        slots[options[bit]] = 1
    return dict(locked=digest, coins=flips, permission=slots)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("first","second"))
    ap.add_argument("block", type=int, choices=range(1,9))
    ap.add_argument("--folder", type=Path, default=Path("records"))
    ap.add_argument("--screen", type=Path, default=Path("pool/screen.jsonl"))
    args = ap.parse_args()
    folder = args.folder
    folder.mkdir(exist_ok=True, parents=True)
    path = folder/f"R{args.block}-{args.stage}.json"
    if path.exists():
        raise FileExistsError("existing allocation")
    d = first(args.block,args.screen) if args.stage=="first" else second(args.block,folder)
    d["utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    with path.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(d, f, indent=1)
        f.write("\n")
    print(json.dumps(d))


if __name__ == "__main__":
    main()
