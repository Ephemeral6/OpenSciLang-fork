"""Retrospective feasibility of common station rules on four ordered coordinates.
Distances are measured on the source wind lattice with one-third increments for D.
"""
from collections import defaultdict
from decimal import Decimal
from itertools import product, combinations
from pathlib import Path
import csv
import sys

TARGET = ("2015-12", "2019-12")
JAN = "2016-01"
LATE = "2015-11"
SG = "SNM00048698"
SCALE = 3*10**10
ALL = ("eligible", "issue")


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def write(folder, name, rows):
    folder.mkdir(exist_ok=True, parents=True)
    with (folder/(name+".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: format(v, ".12g") if isinstance(v, float) else v for k,v in r.items()})


def point(row, old):
    def get(k):
        x = Decimal(row[k])*SCALE
        assert x == int(x)
        return int(x)
    lag = int(Decimal(old["u40"])*SCALE)
    assert lag % 3 == 0 and get("u40") % 3 == 0
    d = (lag-get("u40"))//3
    assert abs(d-(get("T")-get("B"))) <= 6
    return (get("u30"), get("u50"), -get("u40"), d)


def inputs(root):
    rows = read(root/"primary.csv")
    groups = {}
    def index(month):
        y, m = [int(p) for p in month.split("-")]
        return 12*y + m
    records = {(r["station"], index(r["month"])):r for r in rows}
    assert len(records) == len(rows)
    for criterion in ALL:
        d = defaultdict(dict)
        for row in rows:
            if row["station"] == SG or row[criterion] != "1":
                continue
            m = row["month"]
            assert row["station"] not in d[m]
            d[m][row["station"]] = point(row, records[row["station"], index(m)-3])
        groups[criterion] = {m: a for m, a in sorted(d.items()) if len(a)>=5}
    return groups


def gap(anchor, y):
    return max(a-b for a,b in zip(anchor, y))


def depth(group):
    return len(group)//2+1


def combine(group, silent, shift=0):
    return [code for code, x in group.items() if all(gap(x, y) > shift for y in silent)]


def bounds(data):
    jan = data[JAN]
    k = len(jan)-depth(jan)+1
    out = []
    for subset in combinations(sorted(jan), k):
        qs, votes = [], []
        for m in TARGET:
            gaps = sorted((min(gap(x, jan[u]) for u in subset)
                           for x in data[m].values()), reverse=True)
            qs.append(gaps[depth(data[m])-1])
            votes.append(sum(t>0 for t in gaps))
        out.append(dict(silent=" ".join(subset), count15=votes[0], count19=votes[1],
                        q15=qs[0], q19=qs[1], upper=min(qs)))
    return out


def sets(mask):
    while mask:
        j = mask & -mask
        yield j.bit_length()-1
        mask ^= j


class Orthants:
    """Fit an explicit union and prove a lower bound with January-only relaxations."""
    def __init__(self, data, forbidden, shift):
        self.shift = shift
        self.data = data
        self.silent = [data[JAN][s] for s in forbidden]
        self.first = len(data[TARGET[0]])
        self.thresholds = [depth(data[m]) for m in TARGET]
        self.pairs = [(m, s) for m in TARGET for s in sorted(data[m])]
        self.x = [data[m][s] for m, s in self.pairs]
        self.all = (1 << len(self.x))-1
        self.one = (1 << self.first)-1
        self.legal = sum(1<<j for j, x in enumerate(self.x)
                         if min(gap(x, y) for y in self.silent) > shift)
        self.others = [(m, sorted(v.items())) for m, v in data.items() if m not in TARGET]
        self.mins = {}

    def enough(self, mask):
        return ((mask & self.one).bit_count() >= self.thresholds[0] and
                (mask & ~self.one).bit_count() >= self.thresholds[1])

    def up(self, j, v):
        return sum(1<<i for i, x in enumerate(self.x) if x[j] >= v)

    def outer(self):
        # For each silent January station every allowable box must
        # exceed at least one coordinate. Enumerate those coordinates.
        patterns = [[self.up(j, y[j]+self.shift+1) for j in range(4)] for y in self.silent]
        candidates = set()
        for parts in product(*patterns):
            x = self.all
            for p in parts:
                x &= p
            if x:
                candidates.add(x)
        maximal = [s for s in sorted(candidates) if not any(t != s and t&s == s for t in candidates)]
        for n in range(1, len(maximal)+1):
            valid = []
            for indexes in combinations(range(len(maximal)), n):
                u = 0
                for j in indexes:
                    u |= maximal[j]
                if self.enough(u):
                    valid.append(indexes)
            if valid:
                return maximal, n, valid
        raise ValueError("targets not covered")

    def candidates(self):
        # All subsets of target rows realizable by one orthant.
        boxes = {self.all}
        for j in range(4):
            cuts = set(self.up(j, x[j]) for x in self.x)
            boxes = {mask & v for mask in boxes for v in cuts}
            boxes.discard(0)
        return sorted((s for s in boxes if not s & ~self.legal), key=lambda x:(-x.bit_count(),x))

    def anchor(self, mask):
        if mask not in self.mins:
            self.mins[mask] = tuple(min(self.x[i][j] for i in sets(mask)) for j in range(4))
        return self.mins[mask]

    def precompute(self, pool):
        # For each time and each coordinate, speed up repeated comparisons.
        y = []
        self.times = []
        for m, sites in self.others:
            start = len(y)
            y += [x for label, x in sites]
            self.times.append((((1 << len(sites))-1)<<start, len(sites)//2))
        self.times.sort(key=lambda v:v[1])
        sets1 = {}
        for j in range(4):
            for u in set(x[j] for x in self.x):
                sets1[j,u] = sum(1<<i for i,v in enumerate(y) if v[j]+self.shift>=u)
        def bits(s):
            x = self.anchor(s)
            return sets1[0,x[0]] & sets1[1,x[1]] & sets1[2,x[2]] & sets1[3,x[3]]
        self.negative = {s: bits(s) for s in pool}
        # Only check months in which the maximal union could reach quorum.
        bad = 0
        for b in self.negative.values():
            bad |= b
        self.times = [(t,c) for t,c in self.times if (bad & t).bit_count()>c]
        return [s for s in pool if self.clean(self.negative[s])]

    def clean(self, neg):
        return all((neg&t).bit_count()<=c for t,c in self.times)

    def solve(self):
        maximal, n, good = self.outer()
        pool = self.candidates()
        pool = [p for p in pool if all(gap(self.anchor(p),v)>self.shift for v in self.silent)]
        pool = self.precompute(pool)
        bins = [[s for s in pool if (s & r) == s] for r in maximal]
        for mask in pool:
            assert any(mask&r == mask for r in maximal)
        calls = 0
        for ix in good:
            # Try to sharpen the few boxes in the relaxed cover.
            need = []
            for j in ix:
                field = 0
                for k in ix:
                    if k != j:
                        field |= maximal[k]
                need.append([s for s in bins[j] if self.enough(field | s)])
            need.sort(key=len)
            for trial in product(*need):
                calls += 1
                yes = no = 0
                for cut in trial:
                    yes |= cut
                    no |= self.negative[cut]
                if self.enough(yes) and self.clean(no):
                    return n, maximal, trial, calls
        return n, maximal, None, calls


def relaxed_size(data, names, delta):
    obj = Orthants(data, names, delta)
    if not obj.enough(obj.legal):
        return 99
    return obj.outer()[1]


def failure_limit(data, names, high, count):
    # All relevant coordinates are integers. Find the first gap where
    # the January-only relaxation is impossible with this many boxes.
    if relaxed_size(data, names, 0) > count:
        return 0
    lo = 0
    assert relaxed_size(data, names, high) > count
    while high-lo>1:
        mid = (lo+high)//2
        if relaxed_size(data, names, mid) > count:
            high = mid
        else:
            lo = mid
    return high


def outcome(data, m, anchors, bound):
    # At target months activation at all perturbations within an OPEN
    # half-gap follows from x >= anchor. Else mark any possible activation.
    target = m in TARGET
    scores = [min(gap(a, x) for a in anchors) for x in data[m].values()]
    nominal = sum(2*s <= bound for s in scores)
    worst = sum(s <= 0 if target else s < bound for s in scores)
    assert (worst >= depth(data[m])) == target
    assert (nominal >= depth(data[m])) == target
    return dict(n=len(scores), required=depth(data[m]), nominal=nominal, extremal=worst)


def convex(data, names, denom=20):
    # Four January negatives, nonnegative integer weights summing to denom.
    jan = [data[JAN][n] for n in names]
    grid = [(a,b,c,denom-a-b-c) for a in range(denom+1)
            for b in range(denom-a+1) for c in range(denom-a-b+1)]
    mixtures = [tuple(sum(z*y[k] for z, y in zip(w, jan)) for k in range(4)) for w in grid]
    records = []
    for name, x in data[TARGET[1]].items():
        headroom, coeff = max((min(v-denom*y for v,y in zip(row,x)), weights)
                              for weights, row in zip(grid, mixtures))
        if headroom >= 0:
            records.append(dict(station=name, denominator=denom,
                                **dict(zip(["w1","w2","w3","w4"], coeff)),
                                margin_numerator=headroom))
    assert len(records)>len(data[TARGET[1]])-depth(data[TARGET[1]])
    return records


def change(data, names):
    # If just one January point moves, only its own dominance inequalities
    # can newly block target stations, after the other three vetoes.
    thresholds = []
    for u in names:
        for m in TARGET:
            possible = [x for x in data[m].values() if
                        all(gap(x, data[JAN][v]) > 0 for v in names if v != u)]
            vals = sorted([gap(x, data[JAN][u]) for x in possible], reverse=True)
            thresholds.append((vals[depth(data[m])-1], u, m))
    delta, which, dec = min(thresholds)
    assert delta > 0 and delta%3 == 0
    altered = {m: dict(d) for m, d in data.items()}
    # Increase 50 hPa and decrease 40 hPa in this station month.
    old = data[JAN][which]
    assert old[2]+delta < 0
    altered[JAN][which] = (old[0], old[1]+delta, old[2]+delta, old[3]+delta//3)
    if "2016-04" in altered and which in altered["2016-04"]:
        h = altered["2016-04"]
        h[which] = (*h[which][:3], h[which][3]-delta//3)
    after = max(row["upper"] for row in bounds(altered))
    assert after <= 0
    return [dict(station=u, target_month=m, critical=t, minimum=int(t==delta),
                 du50=delta/SCALE if t==delta else "", du40=-delta/SCALE if t==delta else "",
                 new_upper=after if t==delta else "") for t,u,m in thresholds]


def raw_cut(data, names, delta):
    # Adversarial changes of size delta/2 to monthly winds in the
    # three critical months. D changes by one third as much.
    # Double the units so no rounding is necessary.
    assert delta % 3 == 0
    changed = {m: dict(d) for m,d in data.items()}
    for m in (*TARGET, JAN):
        for c, x in data[m].items():
            direction = (1 if c in names else 0) if m == JAN else -1
            shift = direction*delta
            changed[m][c] = (2*x[0]+shift, 2*x[1]+shift, 2*x[2]+shift, 2*x[3]+shift//3)
            assert changed[m][c][2] < 0
    return changed


def experiment(root, out):
    tree = inputs(root)
    diagnostics, thresholds, results, certs, games = [], [], [], [], []
    controls, linear, shifts, common = [], [], [], []
    for field, data in tree.items():
        tests = bounds(data)
        assert len(tests) == 35 and sum(t["upper"] > 0 for t in tests) == 1
        best = max(tests, key=lambda t: t["upper"])
        names = best["silent"].split()
        delta = best["upper"]
        certs += [dict(pool=field, **t) for t in tests]
        convex_rows = convex(data, names)
        linear += [dict(pool=field, **t) for t in convex_rows]
        changed = change(data, names)
        shifts += [dict(pool=field, **x) for x in changed]
        print(field, "convex exclusions", len(convex_rows), "critical", [x for x in changed if x["minimum"]])
        # Same three dates, two different extensions of the point labels.
        silent = [data[JAN][s] for s in names]
        permissive = lambda v: all(gap(v,u)>0 for u in silent)
        anchors = [x for m in TARGET for x in data[m].values() if permissive(x)]
        minimal = lambda v: any(gap(x,v) <= 0 for x in anchors)
        for m in data:
            counts = [sum(rule(v) for v in data[m].values()) for rule in (permissive, minimal)]
            assert (counts[1] >= depth(data[m])) == (m in TARGET)
            if m not in (*TARGET, JAN):
                assert counts[1]+1 < depth(data[m])
            if m in TARGET:
                assert counts[1]-1 >= depth(data[m])
            controls.append(dict(pool=field, month=m, n=len(data[m]),
                                 wide=counts[0], narrow=counts[1]))
        assert failure_limit(data, names, delta, 1) == 0
        for q in [2, 3]:
            g = failure_limit(data, names, delta, q)
            assert g > 0 and (q != 3 or g == delta)
            bad = raw_cut(data, names, g)
            contaminated = [x for x in bounds(bad) if x["upper"]>0]
            if q == 3:
                assert not contaminated
            else:
                assert all(relaxed_size(bad, test["silent"].split(), 0)>2 for test in contaminated)
            obj = Orthants(data, names, g-1)
            n, maximal, sol, trials = obj.solve()
            assert n == q and sol is not None
            anchor = [obj.anchor(s) for s in sol]
            for i, x in enumerate(anchor):
                thresholds.append(dict(pool=field, boxes=q, index=i+1, lattice=SCALE,
                                       gap=g, **dict(zip(("u30","u50","minus40","D"), x))))
            for m in data:
                results.append(dict(pool=field, boxes=q, month=m, **outcome(data, m, anchor, g)))
            # Save extreme January covers at zero, immediately below and at the bound.
            for z in [0, g-1, g]:
                w = Orthants(data, names, z)
                try:
                    sets0, required, choices = w.outer()
                except ValueError:
                    assert not w.enough(w.legal)
                    sets0, required, choices = [], 99, []
                games.append(dict(pool=field, boxes=q, shift=z, min_boxes=required,
                                  maximal_sets=len(sets0), successful=len(choices)))
            diagnostics.append(dict(pool=field, boxes=q, margin=g/(2*SCALE), months=len(data),
                                    candidate_covers=len(obj.negative), trial_count=trials,
                                    january_min=n, january_maximal=len(maximal)))
            print(diagnostics[-1])
            # Cross-use each fitted witness in both coverage conventions.
            for name, pool in tree.items():
                try:
                    for m in pool:
                        outcome(pool, m, anchor, g)
                    ok = 1
                except AssertionError:
                    ok = 0
                common.append(dict(design=field, evaluation=name, boxes=q, works=ok))
    for name, table in (("upper", certs), ("convex", linear), ("changes", shifts),
                        ("controls", controls), ("anchors", thresholds), ("months", results),
                        ("covers", games), ("results", diagnostics), ("cross", common)):
        write(out, name, table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    experiment(*map(Path, sys.argv[1:3]))
