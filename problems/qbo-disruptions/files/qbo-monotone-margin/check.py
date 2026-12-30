"""Independent verifier for the separation certificates, without the search code."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from collections import defaultdict
from pathlib import Path
import csv
import sys

REF = ("2015-12", "2019-12")
JAN = "2016-01"
S = 30_000_000_000


def load(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def exact(s):
    y = F(s)*S
    assert y.denominator == 1
    return y.numerator


def read(source, key):
    data = defaultdict(dict)
    by_station = defaultdict(list)
    for r in load(source/"primary.csv"):
        if r["station"] != "SNM00048698":
            by_station[r["station"]].append(r)
    for code, a in by_station.items():
        a.sort(key=lambda x:x["month"])
        assert len(a) == 432
        for j, v in enumerate(a):
            valid = 3 <= j < len(a)-1 and all(z["u40"] for z in a[j-3:j+1]) and exact(v["u40"])>0
            if key == "eligible":
                valid = valid and bool(a[j+1]["u40"])
            assert int(valid) == int(v[key])
            if valid:
                x = exact(v["u40"])
                data[v["month"]][code] = (exact(v["u30"]), exact(v["u50"]), -x, (exact(a[j-3]["u40"])-x)//3)
    return {k:v for k,v in data.items() if len(v)>=5}


def dominated(x,y):
    return all(a <= b for a,b in zip(x,y))


def memberships(points):
    good = []
    for subset in combinations(sorted(points[JAN]), 4):
        eligible = []
        for m in REF:
            tot = sum(all(not dominated(x, points[JAN][u]) for u in subset) for x in points[m].values())
            eligible.append(2*tot > len(points[m]))
        if all(eligible):
            good.append(subset)
    return good


def test_upper(source, u, doubled, raw, size):
    # Doubled inputs. Each target moves downward, the four nontriggers upward.
    # For raw winds the 3-month term changes only one third as much.
    d = {}
    for m in (*REF, JAN):
        d[m] = {}
        for key, x in source[m].items():
            f = doubled*((key in u) if m == JAN else -1)
            d[m][key] = tuple(2*v+(f//3 if raw and j == 3 else f) for j,v in enumerate(x))
            assert d[m][key][2] < 0
    legal = memberships(d)
    if size == 3:
        assert legal == []
        return 0
    assert legal == [u]
    # Reject every possible assignment of a violated coordinate at each veto.
    # Encode the target rows an orthant could cover as two independent bit masks.
    covers = []
    for axes in product(range(4), repeat=4):
        pair = []
        for m in REF:
            covered = 0
            for i, x in enumerate(d[m].values()):
                if all(x[j] > d[JAN][s][j] for j,s in zip(axes, u)):
                    covered |= 1 << i
            pair.append(covered)
        covers.append(tuple(pair))
    num = 0
    for trial in combinations_with_replacement(covers, size):
        mask = [0, 0]
        for a, b in trial:
            mask[0] |= a
            mask[1] |= b
        assert any(2*f.bit_count() <= len(d[m]) for f,m in zip(mask, REF))
        num += 1
    return num


def verify_thresholds(data, design, q, anchors):
    chosen = [r for r in anchors if r["pool"] == design and int(r["boxes"]) == q]
    assert len(chosen) == q
    bound = int(chosen[0]["gap"])
    assert bound>0 and all(int(r["gap"]) == bound and int(r["lattice"]) == S for r in chosen)
    theta = [tuple(2*int(r[k])-bound for k in ("u30","u50","minus40","D")) for r in chosen]
    votes = []
    for m, g in data.items():
        affected = 0
        nominal = 0
        for x in g.values():
            high = tuple(2*v+bound for v in x)
            low = tuple(2*v-bound for v in x)
            nominal += int(any(dominated(box, tuple(2*v for v in x)) for box in theta))
            if m in REF:
                affected += int(any(dominated(box, low) for box in theta))
            else:
                # Strict inequality: perturbations are smaller than the radius.
                affected += int(any(all(a < b for a,b in zip(box, high)) for box in theta))
        assert (2*affected>len(g)) == (2*nominal>len(g)) == (m in REF)
        votes.append((m, nominal, affected))
    return bound, votes


def extra(data, u, out, field):
    records = [r for r in load(out/"convex.csv") if r["pool"] == field]
    assert len(set(r["station"] for r in records)) == 10
    for row in records:
        c = [int(row["w"+str(j)]) for j in range(1,5)]
        total = sum(c)
        assert total == 20 and min(c)>=0
        point = [sum(w*data[JAN][s][k] for w,s in zip(c,u)) for k in range(4)]
        x = data[REF[1]][row["station"]]
        assert min(a-total*b for a,b in zip(point,x)) == int(row["margin_numerator"]) >= 0
    positive = []
    for m in REF:
        kept = [x for x in data[m].values() if all(not dominated(x, data[JAN][s]) for s in u)]
        assert 2*(len(kept)-1) > len(data[m])
        positive.extend(kept)
    for m in data:
        if m in REF or m == JAN:
            continue
        count = sum(any(dominated(x, y) for x in positive) for y in data[m].values())
        assert 2*(count+1)<=len(data[m])
    rows = [r for r in load(out/"changes.csv") if r["pool"] == field]
    assert len(rows) == 8
    opt = min(int(r["critical"]) for r in rows)
    assert opt > 0
    for s in u:
        old = data[JAN][s]
        # Integer grid. One tick below the first possible contact
        # represents all real changes strictly smaller than opt.
        data[JAN][s] = tuple(t+opt-1 for t in old)
        assert memberships(data) == [u]
        data[JAN][s] = old
    place = "MYM00096481"
    old = data[JAN][place]
    data[JAN][place] = (old[0], old[1]+opt, old[2]+opt, old[3]+opt//3)
    assert old[2]+opt<0 and memberships(data) == []
    data[JAN][place] = old
    return opt


def run(source, out):
    anchors = load(out/"anchors.csv")
    for field in ("eligible","issue"):
        d = read(source, field)
        assert len(d) == (204 if field == "eligible" else 208)
        assert len(d[JAN]) == 7
        u, = memberships(d)
        assert len(u) == 4
        print(field, "silent", *u)
        assert test_upper(d, u, 0, False, 1) == 256
        for size in (2, 3):
            gap, votes = verify_thresholds(d, field, size, anchors)
            for design in ("eligible", "issue"):
                verify_thresholds(d, design, size, anchors)
            for raw in (False, True):
                rejected = test_upper(d, u, gap, raw, size)
                assert rejected == (32896 if size == 2 else 0)
            print(size, F(gap,2*S), [t for t in votes if t[0] in (*REF, JAN)])
        print("one-month distance", F(extra(d, u, out, field), S))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
