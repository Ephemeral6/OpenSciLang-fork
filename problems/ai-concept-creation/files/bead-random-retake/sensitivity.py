"""Exploratory validity sensitivity after observing the primary effect.

Two questions: what if a usable individual table were kept even in a failed
world, and what is the smallest possible gap if the rule gave failed worlds
arbitrary credit between zero and the graph ceiling? This is a scoring stress
test, not imputation of an unobserved correct answer.
"""
import json
from pathlib import Path
from fractions import Fraction as F
from statistics import mean
import sys
from analyze import exact_test


def main(source):
    sys.path.insert(0, str(source))
    from loom import conflict, evaluate
    from referee import session
    data = json.loads(Path("ratings.json").read_text(encoding="ascii"))
    pool = json.loads(Path("cache/chosen.json").read_text(encoding="ascii"))
    logs = json.loads(Path("sessions.json").read_text(encoding="utf-8"))
    saved, bound, finalbound, paired_first, matched = [], [], [], [], []
    kept = []
    for block, spec in data["blocks"].items():
        ids=logs[block+"-first"]["ids"]
        by_arm = {}
        for key, r in spec["rows"].items():
            access = r["access"]
            values = {}
            for t,rating in enumerate(r["ratings"]):
                _, proposed = session(logs[key+f"_{t+1}"]["answer"])
                rows = []
                for ident, original, tables in zip(ids,rating["rows"],proposed,strict=True):
                    case = pool[ident]
                    usable = []
                    for table in tables:
                        try:
                            if conflict(case["world"],table) is None:
                                usable.append(table)
                        except ValueError:
                            continue
                    res = evaluate(case["world"],case["base"],case["group"],usable)
                    m = original["before"]
                    a = F(original["extra"],m)
                    ceiling = F(m-original["floor"],m)
                    ok = original["status"]=="ok"
                    b = F(res["extra"],m)
                    assert a<=b<=ceiling
                    if ok:
                        assert a==b
                    elif b>a:
                        kept.append((key,t+1,ident))
                    # In a lower bound on (change if access minus change if no access),
                    # maximize credit for failures in the access first or no-access last.
                    minimizer = ceiling if not ok and t!=access else a
                    rows.append((ok,a,b,minimizer))
                values[t] = rows
            by_arm[r["advice"],access] = values
        for advice in ("lesson","ablated"):
            allow,no = by_arm[advice,1],by_arm[advice,0]
            def changes(i):
                return [(a2[i]-a1[i])-(b2[i]-b1[i]) for a1,a2,b1,b2 in
                        zip(allow[0],allow[1],no[0],no[1],strict=True)]
            saved.append(mean(changes(2)))
            bound.append(mean(changes(3)))
            finalbound.append(mean(x[3]-y[3] for x,y in zip(allow[1],no[1])))
            okfirst = [x[0] and y[0] for x,y in zip(allow[0],no[0])]
            sub = [d for d,ok in zip(changes(1),okfirst) if ok]
            matched.extend(sub)
            paired_first.append(mean(sub) if sub else None)
    print("valid table recovered positive credit in",len(kept),"world attempts",kept)
    print("retain clean tables",exact_test(saved))
    print("worst change gap",float(mean(bound)),"worst final gap",float(mean(finalbound)))
    print("both first answers valid, descriptive only",len(matched),float(mean(matched)),
          "of 16 pairs with at least one such world",sum(x is not None for x in paired_first))


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path("../bead-lesson-pilot"))
