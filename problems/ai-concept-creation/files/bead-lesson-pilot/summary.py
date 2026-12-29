"""Summarize the matched four-block pilot. Python 3.12, standard library only."""
from collections import Counter
from datetime import datetime
from pathlib import Path
import hashlib
import json
import statistics as st

from draw import arrangement


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def tables(raw):
    a = raw.strip()
    if a.startswith("```"):
        a = "\n".join(a.splitlines()[1:-1])
    return json.loads(a)["worlds"]


def run():
    draw = read("draw.json")
    arms = read("arms.json")
    assert hashlib.sha256(Path("arms.json").read_bytes()).hexdigest() == draw["arm_sha256"]
    order, held = arrangement(draw["seeds"])
    assert held == read("held.json") and order == draw["order"]
    data = read("ratings.json")
    logs = read("sessions.json")
    assert len(logs) == 84
    expect = set()
    actual, stamps = {}, []
    for block, trial in data.items():
        people = ["teacher"] if block.startswith("T") else order[block]
        n = int(block[-1])
        if not block.startswith("T"):
            a = arms[block]
            assert len({len(a[k]) for k in ("generic", "wrong", "ablated", "lesson")}) == 1
            assert a["lesson"].startswith(logs[f"T{n}_3"]["answer"])
        for i, who in enumerate(people, 1):
            person = block if who == "teacher" else f"{block}s{i}"
            for j in (1, 2, 3):
                key = person+"_"+str(j)
                expect.add(key)
                log = logs[key]
                def instant(t):
                    return datetime.strptime(t, "%Y-%m-%d %H:%M:%S UTC")
                start, stop = [instant(log[t]) for t in ("start", "observed")]
                assert stop >= start
                if j==1 and who!="teacher":
                    assert (arms[block][who] in log["prompt"] if who!="blank"
                            else "附带建议" not in log["prompt"])
                    for w in held[block]:
                        assert "，".join("↔".join(pair) for pair in w["moves"]) in log["prompt"]
                if j>1:
                    assert start >= instant(logs[f"{person}_{j-1}"]["observed"])
                if j==3:
                    continue
                result = trial["sessions"][key]
                assert not result["format_failure"]
                stamps.append((j, (stop-start).total_seconds()))
                t = tables(log["answer"])
                actual[who, j, n] = {
                    "score": result["mean"],
                    "calls": result["cells"],
                    "valid": sum(r["status"]=="ok" for r in result["rows"]),
                    "nonzero": sum(r["extra"]>0 for r in result["rows"]),
                    "empty": sum(r["status"]=="empty" for r in result["rows"]),
                    "fraction": st.mean(r["fraction"] for r in result["rows"] if r["fraction"] is not None),
                    "tables": sum(map(len, t)),
                    "nonbijective": sum(any(len(set(f))!=len(f) for f in table[1:])
                                       for row in t for table in row),
                    "max_width": max([len(table[1]) for row in t for table in row]+[0]),
                }
    assert set(logs)==expect
    assert max(v["observed"] for k, v in logs.items() if k.startswith("T")) < min(
        v["start"] for k, v in logs.items() if k.startswith("H"))
    names = ["teacher","blank","exhort","generic","ablated","lesson","wrong"]
    for j in (1,2):
        print("stage", j)
        print("arm  four block scores  mean  room fraction  valid  improved  empty  non-bijective  tables  cells")
        val = {}
        for who in names:
            rows = [actual[who, j, n] for n in range(1,5)]
            val[who] = [r["score"] for r in rows]
            print(who, *(f"{x:.6f}" for x in val[who]), f"{st.mean(val[who]):.6f}",
                  f"{st.mean(r['fraction'] for r in rows):.6f}",
                  *(sum(r[k] for r in rows) for k in ("valid","nonzero","empty","nonbijective","tables")),
                  [r["calls"] for r in rows])
        for other in names[1:]:
            if other=="lesson":
                continue
            diff = [a-b for a,b in zip(val["lesson"], val[other])]
            print("lesson minus",other,*(f"{x:.6f}" for x in diff),
                  "mean",f"{st.mean(diff):.6f}","wins",sum(x>0 for x in diff))
        print("response collection seconds", min(t for k,t in stamps if k==j),
              max(t for k,t in stamps if k==j))
    for pop in (names[:1],names[1:]):
        base = [x for b in data if b[0] == ("T" if pop == names[:1] else "H")
                for x in data[b]["baseline"]]
        print(pop[0], "room average/min/max",st.mean(x["room"] for x in base),
              min(x["room"] for x in base),max(x["room"] for x in base),
              "greedy", [st.mean(x["greedy"][k] for x in base) for k in range(3)],
              "all 4 union",st.mean(x["union"] for x in base))
        for j in (1,2):
            group = [actual[who, j, n] for who in pop for n in range(1,5)]
            print(j,st.mean(r["score"] for r in group),
                  sum(r["valid"] for r in group),sum(r["nonzero"] for r in group),
                  Counter(r["max_width"] for r in group))
        shifts = [actual[who,2,n]["score"]-actual[who,1,n]["score"] for who in pop for n in range(1,5)]
        print("shifts", st.mean(shifts), min(shifts), max(shifts),
              "sessions with higher scores",sum(x>0 for x in shifts))


if __name__ == "__main__":
    run()
