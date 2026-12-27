#!/usr/bin/env python3
"""One-pass evaluation. Default/dev cannot create a held-out question.

CC BY 4.0, dainuofei. The public result file disables the original one-time
entry point. The reader and all auxiliary predictions share one blind pass.
"""
import hashlib
import json
import os
import platform
from pathlib import Path
import random
import sys
import tempfile
from datetime import datetime, timezone

import numpy as np
from measure import Measures, HERE, rel
import exam

ROOT = HERE.parents[3]
SCRATCH = ROOT / ".cache"
RESULT = HERE / "results.json"
MANIFEST = HERE / "frozen.json"
CHILD = str(HERE / "panel.py")


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hashes():
    paths = [HERE / name for name in (
        "reader.py", "panel.py", "train.py", "measure.py", "evaluate.py",
        "summarize.py", "checks.py", "protocol.md", "model.json", "even.json", "odd.json")]
    paths += [HERE.parents[1] / x for x in (
        "tools/exam.py", "tools/usage.py", "tools/reliability.py", "data/corpus.json")]
    return {str(p.relative_to(ROOT)): sha(p) for p in paths}


def store(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(data, f, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        f.write("\n")


def historical(seed):
    """Observe anonymous indices in the initial draw; don't read or store labels."""
    rng = random.Random(seed)
    original = rng.sample
    info = {}

    def initial(population, k):
        rng.sample = original
        selected = original(population, k)
        ordinal = {id(x): i for i, x in enumerate(population)}
        info["targets"] = [ordinal[id(x)] for x in selected]
        info["pool"] = len(population)
        return selected

    rng.sample = initial
    questions, key = exam.make(rng)
    return questions, key, info["targets"], info["pool"]


def collect(number, label, bundle, scratch, judge):
    path = scratch / f"{number}-{label}.json"
    blind = json.loads(path.read_text(encoding="utf-8"))
    stats = judge.block(number, label, *bundle, blind)
    store(scratch/f"{number}-{label}-counts.json", stats)
    all_rows = stats["strata"]["all"]["clusters"]
    n, base, main, gain, loss = (sum(a) for a in list(zip(*all_rows))[:5])
    print(f"{now()} {number} {label} n={n} combined={base} reader={main} "
          f"gain={gain} loss={loss} anonymous clusters={len(all_rows)} "
          f"blind={stats['blind_sha256']}", flush=True)
    return stats


def legacy(number, scratch, judge):
    bundle = ([], [], [])
    start = 1 if number == 1 else 21
    for seed in range(start, start+20):
        qs, key, targets, pool = historical(seed)
        for field, values in zip(bundle, (qs, key, targets)):
            field.extend(values)
    os.environ["ODDS_BLIND_FILE"] = str(scratch / f"{number}-old.json")
    returned = rel.answer(CHILD, bundle[0])
    side = json.loads(Path(os.environ["ODDS_BLIND_FILE"]).read_text(encoding="utf-8"))
    assert returned == [p["full"] for p, z, budget in side]
    return collect(number, "old", (*bundle, pool), scratch, judge)


def official(number, scratch, judge):
    """Call the unedited official main/answer loop once per set.

    Record the return values of make without changing them. The first
    masked list is the very list in occ. Its object identity links to a
    cluster for the evaluator only and vanishes on JSON serialization.
    """
    labels = iter(["D1", "D2", "D4", "D8", "U1", "U2", "U4", "U8"])
    bundles = {}
    original = rel.make

    def observe(rng, occ, size):
        label = next(labels)
        os.environ["ODDS_BLIND_FILE"] = str(scratch / f"{number}-{label}.json")
        result = original(rng, occ, size)
        qs, key, pool = result
        owner = {id(t): j for j, rows in enumerate(occ.values()) for _, t, _ in rows}
        clusters = [owner[id(q["given"][0][0])] for q in qs]
        bundles[label] = qs, key, clusters, pool
        return result

    rel.make = observe
    try:
        rel.use("zh")
        rel.main([CHILD, "--set", str(number)])
    finally:
        rel.make = original
    return {label: collect(number, label, rows, scratch, judge)
            for label, rows in bundles.items()}


def main(mode):
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    if mode not in ("dev", "freeze", "once"):
        raise SystemExit("evaluate.py [dev|freeze|once]")
    if mode != "dev" and RESULT.exists():
        raise SystemExit("Already scored. Use summarize.py; do not re-examine set 2.")
    if os.getenv("PYTHONHASHSEED") != "0":
        raise SystemExit("Use PYTHONHASHSEED=0 for the reference baseline.")
    SCRATCH.mkdir(exist_ok=True)
    if mode == "freeze":
        store(MANIFEST, {"utc": now(), "python": platform.python_version(),
                         "numpy": np.__version__, "sha256": hashes()})
        print("Frozen", now(), sha(MANIFEST))
        return
    if mode == "once":
        manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
        if manifest["sha256"] != hashes():
            raise SystemExit("Frozen files have changed.")
        scratch = SCRATCH / "odds-first"
        scratch.mkdir()  # exclusive sentinel even on interrupted runs
        store(scratch / "started.json", {"utc": now(), "freeze": sha(MANIFEST)})
        print("Frozen input", sha(MANIFEST), flush=True)
    else:
        scratch = Path(tempfile.mkdtemp(dir=SCRATCH, prefix="odds-dev-"))
    print("Start", now(), scratch.name, flush=True)
    judge = Measures()
    result = {}
    for number in ((1, 2) if mode == "once" else (1,)):
        old = legacy(number, scratch, judge)
        result[str(number)] = {"old": old, **official(number, scratch, judge)}
        store(scratch / f"set{number}.json", result[str(number)])
    if mode == "once":
        store(RESULT, {"frozen": sha(MANIFEST), "finished": now(), "sets": result})
        print("Results", sha(RESULT))
    elif RESULT.exists():
        reference = json.loads(RESULT.read_text(encoding="utf-8"))["sets"]["1"]
        print("Exact development record match:", result["1"] == reference)
    print("Done", now())


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) == 2 else "dev")
