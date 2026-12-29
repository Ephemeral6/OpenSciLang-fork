"""Validate the screen, regenerate selected inputs and cache exact partitions.

In a working copy, pass the directory of the bead-lesson-pilot attachments.
The default is the neighbouring directory. Only the standard library is used.
"""
import argparse
import json
import sys
from pathlib import Path


def read(path):
    return Path(path).read_text(encoding="utf-8")


def evaluate_pool(source, folder, cache):
    sys.path.insert(0, str(source))
    from loom import generate, refine, labels, evaluate, mass
    from cache_worlds import get
    def canon(w):
        return tuple(sorted(tuple(sorted(p)) for p in w["moves"]))
    prev = json.loads(read(source/"held.json"))
    seen = {canon(w) for batch in prev.values() for w in batch}
    seen.update(canon(w) for i in range(1,5) for w in generate(81300+i))
    plan = json.loads(read(folder/"selection.json"))
    rows = [json.loads(s) for s in read(folder/"screen.jsonl").splitlines()]
    assert len(rows)==96*len(plan["seeds"])
    picked, ids = [], {}
    for b, seed in enumerate(plan["seeds"]):
        batch = generate(seed, size=96)
        for i, (w, prior, cc, stats) in enumerate(get(cache, f"pool{b}", batch)):
            obj = rows[96*b+i]
            four, extra = obj["four"], obj["anneal"]
            key = f"B{b}W{i+1}"
            assert w == obj["world"] and four["id"] == extra["id"] == key
            assert stats == four["old"] and mass(cc) == four["truth"]
            assert extra["seed"] == 920000+96*b+i and extra["before"] == mass(prior)
            assert extra["prefixes"][-1]["steps"] == 4194304
            assert four["budgets"][-1]["orbits"] == 700624
            pair = four["budgets"][-1]["tables"]
            witness = extra["prefixes"][-1]["tables"]
            for t, count in ((pair, four["budgets"][-1]["two"]),
                             (witness, extra["prefixes"][-1]["left"])):
                r = evaluate(w, prior, cc, t)
                assert r["status"] in ("ok", "empty") and r["before"]-r["extra"] == count
            for t in pair:
                prior = refine(prior, labels(w["n"],t))
            r = evaluate(w, prior, cc, witness)
            assert obj["residual"] == r
            duplicate = canon(w) in seen
            seen.add(canon(w))
            qualifies = not duplicate and 4*r["extra"] >= r["before"]
            take = qualifies and len(picked) < 32
            assert (obj["duplicate"],obj["eligible"],obj["picked"]) == (duplicate,qualifies,take)
            if take:
                picked.append(key)
                ids[key] = {"world":w,"base":prior,"group":cc,"old":pair,"reference":r}
            if (i+1)%8 == 0:
                print("checked",96*b+i+1,"kept",len(picked),flush=True)
    assert [v for sheet in plan["sheets"].values() for v in sheet] == picked[:4*(len(picked)//4)]
    Path(cache,"chosen.json").write_text(json.dumps(ids,separators=(",",":")),encoding="ascii")
    print("eligible",sum(o["eligible"] for o in rows),"duplicates",sum(o["duplicate"] for o in rows))
    print("eligible IDs and integer counts verified")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("source",type=Path,nargs="?",default=Path("../bead-lesson-pilot"))
    ap.add_argument("--folder",type=Path,default=Path("."))
    ap.add_argument("--cache",type=Path,default=Path("cache"))
    evaluate_pool(**vars(ap.parse_args()))
