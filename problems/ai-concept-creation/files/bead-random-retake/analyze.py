"""Re-score the randomized second chance and perform exact paired randomization.

Pass the path to the published bead-lesson-pilot files as first argument, or use
the default sibling. Run verify.py first. JSON output is written to stdout.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
from math import lcm
from pathlib import Path
from statistics import mean
import sys


def load(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def instant(s):
    return datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)


def exact_test(effects):
    """Count all sign flips using a common integer denominator. Include equality."""
    den = lcm(*(e.denominator for e in effects))
    observed = [e.numerator * (den//e.denominator) for e in effects]
    sums = [0]
    for x in observed:
        sums = [s+dx for dx in (-x,x) for s in sums]
    assert len(sums) == 2**len(effects)
    count = sum(s>=sum(observed) for s in sums)
    return {"estimate": float(mean(effects)), "greater_or_equal": count,
            "allocations": len(sums), "p_one_sided": count/len(sums),
            "wins_ties_losses": [sum(x>0 for x in effects),sum(x==0 for x in effects),
                                 sum(x<0 for x in effects)]}


def analyze(source, folder, logs, cache):
    sys.path.insert(0,str(source))
    from referee import score
    from audit import review, check_edges
    old = load(source/"arms.json")
    selection = load(folder/"selection.json")
    chosen = load(cache/"chosen.json")
    assert len(chosen) == 32 and len(selection["sheets"]) == 8
    records = load(logs)
    assert len(records) == 8*10
    results, contrasts, levels, details = {}, [], [], []
    tallies = Counter()
    intervals = [[],[]]
    for block, keys in selection["sheets"].items():
        before, after = (records[f"{block}-{stage}"] for stage in ("first","second"))
        assert before["ids"] == keys
        teacher = before["teacher"]
        assert teacher == "T"+str((int(block[1:])-1)%4+1)
        assert sorted(before["variants"]) == ["ablated","ablated","lesson","lesson"]
        assert sorted(after["permission"]) == [0,0,1,1]
        assigned = datetime.fromisoformat(before["utc"])
        randomized = datetime.fromisoformat(after["utc"])
        rows, paired = {}, {}
        batch = []
        for ident, card in zip(keys, before["cards"], strict=True):
            obj = chosen[ident]
            assert card["world"] == obj["world"] and card["old"] == obj["old"]
            batch.append((obj["world"],obj["base"],obj["group"],[]))
            tallies["edge_instances"] += check_edges(obj["world"],obj["base"],obj["group"])
        for slot,(advice,arm) in enumerate(zip(before["variants"],after["permission"],strict=True)):
            name = f"{block}s{slot+1}"
            first, second = (records[name+"_"+j] for j in ("1","2"))
            # The digest covers actual UTF-8 prompt, answer and timestamps in the
            # initial file. JSON presentation in the archive is otherwise arbitrary.
            blob = (json.dumps(first, ensure_ascii=False, indent=2)+"\n").encode("utf-8")
            assert hashlib.sha256(blob).hexdigest() == after["locked"][slot]
            assert assigned <= instant(first["start"]) <= instant(first["observed"]) <= randomized
            assert randomized <= instant(second["start"]) <= instant(second["observed"])
            for j, record in enumerate((first, second)):
                intervals[j].append((instant(record["observed"])-instant(record["start"])).total_seconds())
            expected = old["H"+teacher[1:]][advice]
            assert expected in first["prompt"]
            for card in before["cards"]:
                assert "，".join("↔".join(pair) for pair in card["world"]["moves"]) in first["prompt"]
                assert json.dumps(card["old"], separators=(",",":")) in first["prompt"]
            assert ("functions.exec" in second["prompt"]) == bool(arm)
            ratings, values = [], []
            for j, record in enumerate((first, second)):
                result = score(batch,record["answer"])
                ratings.append(result)
                try:
                    from referee import session
                    _, tables = session(record["answer"])
                except ValueError:
                    tables = [None]*4
                values.append(mean(Fraction(r["extra"],r["before"]) for r in result["rows"]))
                for (w,base,cc,_), item, r in zip(batch, tables, result["rows"],strict=True):
                    label = review(w["moves"],item,base,cc,r)
                    tallies[f"stage{j+1}_{label}"] += 1
            start, end = values
            pair_key=(advice,arm)
            assert pair_key not in paired
            paired[pair_key] = (start,end)
            rows[name] = {"advice":advice, "access":arm, "ratings":ratings}
            details.append((block,name,advice,arm,ratings))
        terms = {}
        for index, label in enumerate(("lesson","ablated")):
            slots = [k for k,v in enumerate(before["variants"]) if v==label]
            assert after["permission"][slots[after["coins"][index]]] == 1
            (x0,x1),(y0,y1)=paired[label,1],paired[label,0]
            effect = (x1-x0)-(y1-y0)
            contrasts.append(effect)
            levels.append(x1-y1)
            terms[label]=float(effect)
        results[block]={"rows":rows,"contrasts":terms}

    stats = {}
    for arm in (0,1):
        for variant in ("lesson","ablated","all"):
            sample=[rs for _,_,v,a,rs in details if a==arm and (variant=="all" or v==variant)]
            tag = f"{variant}/{arm}"
            info = {"sessions":len(sample)}
            for phase in (0,1):
                rows = [row for rs in sample for row in rs[phase]["rows"]]
                info[str(phase+1)] = {
                    "mean":mean(r["score"] for r in rows),
                    "valid":sum(r["status"]=="ok" for r in rows),
                    "improved_worlds":sum(r["extra"]>0 for r in rows),
                    "calls":[rs[phase]["cells"] for rs in sample],
                    "empty":sum(r["status"]=="empty" for r in rows),
                    "whole_format":sum(rs[phase]["format_failure"] for rs in sample)}
            info["change"] = info["2"]["mean"]-info["1"]["mean"]
            info["more_valid"] = sum(a["status"]!="ok" and b["status"]=="ok"
                             for rs in sample for a,b in zip(rs[0]["rows"], rs[1]["rows"]))
            info["lost_valid"] = sum(a["status"]=="ok" and b["status"]!="ok"
                             for rs in sample for a,b in zip(rs[0]["rows"], rs[1]["rows"]))
            info["improved_sessions"] = sum(rs[1]["mean"]>rs[0]["mean"] for rs in sample)
            stats[tag] = info
    for label in ("lesson","ablated"):
        stats["effect/"+label]=float(mean(contrasts[0 if label=="lesson" else 1::2]))
    refs = [o["reference"] for o in chosen.values()]
    return {"test":exact_test(contrasts), "final_difference":float(mean(levels)),
            "stats":stats,"audit":dict(tallies),"collection_range":[[min(x),max(x)] for x in intervals],
            "witness":mean(r["score"] for r in refs),
            "room":mean(1-r["floor"]/r["before"] for r in refs),"blocks":results}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("source",type=Path,nargs="?",default=Path("../bead-lesson-pilot"))
    ap.add_argument("--folder",type=Path,default=Path("."))
    ap.add_argument("--cache",type=Path,default=Path("cache"))
    ap.add_argument("--logs",type=Path,default=Path("sessions.json"))
    print(json.dumps(analyze(**vars(ap.parse_args())),allow_nan=False))
