"""Lock and screen a fresh pool. Uses the separately archived pilot code.

To review the stored outcome, run verify.py first. This script is only needed to
repeat the expensive non-model screening. Pass the folder containing loom.py and
two already compiled executables. Compile anneal.cpp with -DONE_RUN, four.cpp as
in the pilot. Do not reuse an existing destination directory.
"""
import argparse
import json
import secrets
import subprocess
import sys
from pathlib import Path


def read_output(prog, message):
    raw = subprocess.run([str(prog)], input=message+"\n", capture_output=True,
                         text=True, encoding="ascii", check=True)
    return [json.loads(line) for line in raw.stdout.splitlines()]


def run(source, four, one, folder, repeat):
    sys.path.insert(0, str(source))
    from loom import generate, setup, labels, refine, evaluate
    folder.mkdir(exist_ok=False)
    draws = list(repeat) if repeat else [secrets.randbits(32) for _ in range(4)]
    prior = json.loads((source/"held.json").read_text(encoding="utf-8"))
    def canon(w):
        return tuple(sorted(tuple(sorted(a)) for a in w["moves"]))
    known = {canon(w) for cases in prior.values() for w in cases}
    known.update(canon(w) for i in range(1,5) for w in generate(81300+i))
    ready = []
    candidate_seeds = []
    with (folder/"screen.jsonl").open("x", encoding="ascii", newline="\n") as output:
        for batch in range(4):
            # Fix the whole batch before running either control.
            case_seed = draws[batch]
            candidate_seeds.append(case_seed)
            cases = generate(case_seed, size=96)
            tasks = [f"B{batch}W{i+1} "+" ".join(sum(w["moves"], []))
                     for i,w in enumerate(cases)]
            (folder/f"batch{batch}.json").write_text(
                json.dumps(dict(seed=case_seed, cases=cases)), encoding="ascii")
            print("begin",batch,case_seed,flush=True)
            small = read_output(four, "\n".join(tasks))
            assert len(small) == 96
            for i, (w, line, row) in enumerate(zip(cases, tasks, small, strict=True)):
                assert row["id"] == line.split()[0]
                key = canon(w)
                duplicate = key in known
                known.add(key)
                base, ref, stats = setup(w)
                assert stats == row["old"]
                pair = row["budgets"][-1]["tables"]
                message = " ".join([row["id"], str(920000+batch*96+i), *sum(w["moves"], []),
                                    *map(str,base),str(len(pair)),*sum(pair,[])])
                witness, = read_output(one, message)
                assert len(witness["prefixes"]) == 4
                candidate = witness["prefixes"][-1]["tables"]
                old_check = evaluate(w, base, ref, pair)
                new_check = evaluate(w, base, ref, candidate)
                assert old_check["status"] in ("ok","empty") and new_check["status"] in ("ok","empty")
                assert old_check["before"]-old_check["extra"] == row["budgets"][-1]["two"]
                assert new_check["before"]-new_check["extra"] == witness["prefixes"][-1]["left"]
                for t in pair:
                    base = refine(base, labels(8, t))
                res = evaluate(w, base, ref, candidate)
                eligible = not duplicate and 4*res["extra"] >= res["before"]
                picked = eligible and len(ready)<32
                item = dict(world=w, duplicate=duplicate, four=row, anneal=witness,
                            residual=res, eligible=eligible, picked=picked)
                if picked:
                    ready.append(row["id"])
                print(json.dumps(item, separators=(",",":")), file=output, flush=True)
                print(row["id"],"score",round(res["score"],4),"selected",len(ready),flush=True)
            if len(ready)>=32:
                break
    count = len(ready)//4
    data = {"seeds": candidate_seeds, "sheets": {
        f"R{i+1}":ready[4*i:4*i+4] for i in range(count)}}
    (folder/"selection.json").write_text(json.dumps(data, indent=2), encoding="ascii")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("source", "four", "one", "folder"):
        ap.add_argument(k, type=lambda v:Path(v).resolve())
    ap.add_argument("--repeat",type=int,nargs="+")
    run(**vars(ap.parse_args()))
