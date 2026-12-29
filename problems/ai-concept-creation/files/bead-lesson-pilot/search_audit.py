"""Check every search output on every old cell and calculate the comparison.

Run after referee.py, with the ratings in ratings.json. The order of the input
stream is part of the specification. No random seeds are selected by score.
"""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json
import statistics as st
import sys
from loom import evaluate, mass


def main(path):
    scores = json.loads(Path("ratings.json").read_text(encoding="utf-8"))
    rows = [json.loads(l) for l in Path(path).read_text(encoding="ascii").splitlines()]
    expected = [f"{letter}{i}-{j}" for letter in ("T", "H")
                for i in range(1,5) for j in range(1,5)]
    assert len(rows) == 8*len(expected)
    out = {}
    for index, name in enumerate(expected):
        cases = rows[index*8:(index+1)*8]
        obj = json.loads(Path(f"cache/{name}.json").read_text(encoding="utf-8"))
        w, base, group = [obj[k] for k in ("world","base","group")]
        block, number = name.split("-")
        slot = int(number)-1
        previous = scores[block]["baseline"][slot]["greedy"][-1]
        before = mass(base)
        seen = {}
        for seed, case in enumerate(cases, 910000+8*index):
            assert seed == case["seed"] and case["id"] == name and case["before"] == before
            assert len(case["prefixes"]) == 4
            last = previous
            for j, p in enumerate(case["prefixes"]):
                assert p["steps"] == 8192 * 8**j and 0 <= p["valid"] <= 2*8**j
                key = json.dumps(p["tables"])
                if key not in seen:
                    seen[key] = evaluate(w, base, group, p["tables"])
                result = seen[key]
                assert result["status"] in ("empty","ok")
                assert before - result["extra"] == p["left"] and result["score"] >= last-1.e-12
                last = result["score"]
        prefix = [[1-r["prefixes"][j]["left"]/before for r in cases] for j in range(4)]
        sessions = [r["rows"][slot]["score"] for k,r in scores[block]["sessions"].items()
                    if k.endswith("_2")]
        out[name] = {"search": [st.mean(x) for x in prefix],
                     "ranges": [[min(x),max(x)] for x in prefix],
                     "model": st.mean(sessions), "old": previous,
                     "room": 1-mass(group)/before, "distinct_outputs": len(seen)}
    for kind in ("T","H"):
        part = [v for k,v in out.items() if k.startswith(kind)]
        print(kind, "prefixes", [st.mean(v["search"][j] for v in part) for j in range(4)],
              "extended model",st.mean(v["model"] for v in part),
              "last prefix >= extended model in",sum(v["search"][-1] >= v["model"] for v in part),
              "worlds",len(part))
        for i in range(4):
            values = [v for k,v in out.items() if k.startswith(kind+str(i+1))]
            print(kind+str(i+1),"mean over search seeds",st.mean(x["search"][-1] for x in values))
    print("sum of reported process clocks",sum(r["clock_s"] for r in rows))
    print("checked",len(rows)*4,"outputs",sum(v["distinct_outputs"] for v in out.values()),
          "unique within worlds")
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv)>1 else "search.jsonl")
