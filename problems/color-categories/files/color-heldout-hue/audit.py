"""Rebuild distances using direct expected absolute gaps and audit the rotation tables."""
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import comb, lcm
from pathlib import Path
from statistics import mean
import sys

from distances import distance
from predict import exact_reference, peaks, rotations


def absolute(left, right, k):
    n, m = sum(left), sum(right)
    if k is None:
        return F(sum(abs(m*a-n*b) for a,b in zip(left,right)), 2*n*m)
    num = 0
    for a,b in zip(left, right):
        if not a and not b:
            continue
        for i in range(min(a,k)+1):
            ways = comb(a,i)*comb(n-a,k-i)
            num += ways*sum(abs(i-j)*comb(b,j)*comb(m-b,k-j) for j in range(min(b,k)+1))
    return F(num,2*k*comb(n,k)*comb(m,k))


def toy():
    assert distance({"x":3},{"x":9})==0
    assert distance({"x":3},{"y":9})==1
    try:
        distance({},{"x":1})
    except ValueError:
        pass
    else:
        raise AssertionError("empty bin treated as a value")
    tests = 0
    for a,b in [("AABBCD","ABCCC"),("AB","BA"),("AAB","BCC"),("ABBB","AABB")]:
        for k in range(1,min(len(a),len(b))+1):
            costs = []
            for u,v in product(combinations(a,k),combinations(b,k)):
                costs.append(F(sum((Counter(u)-Counter(v)).values()),k))
            assert mean(costs) == distance(Counter(a),Counter(b),k)
            tests += 1
    flat = [F(3,8)]*36
    x = [F(i in (0,8,25)) for i in range(36)]
    assert set(rotations(flat,peaks(x)))==set(rotations(x,peaks(flat)))=={0}
    aligned = rotations(x,peaks(x))
    assert aligned[0] == F(11,12) and max(aligned[1:]) < aligned[0]
    assert rotations(x[2:]+x[:2],peaks(x))[0] < 0
    w = peaks([5,4,3,3]+[1]*32)
    assert w=={0:F(1,3),1:F(1,3),2:F(1,6),3:F(1,6)}
    for a,b in [(aligned,aligned),(aligned,tuple(reversed(aligned)))]:
        t = [u+v for u in a for v in b]
        assert exact_reference({"a":a,"b":b}) == (
            (a[0]+b[0])/2, sum(v>=t[0] for v in t),sum(v>t[0] for v in t),len(t))
    print("small enumeration cases", tests)


def read(directory,name):
    with (directory/name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def close(a,b):
    assert abs(F(a)-b) <= F(1,2*10**10), (a,b)


def main(path,directory):
    toy()
    src = json.loads(path.read_text(encoding="utf-8"))
    coverage = {q["language"]:q["block"] for q in read(directory,"coverage.csv") if q["block"]}
    all_d = {}
    for t in coverage:
        values = list(zip(*src[t]["colorNameBinCounts"]))
        for j, (a,b) in enumerate(zip(values,values[1:]+values[:1])):
            n, m = sum(a), sum(b)
            assert min(n,m)>=5
            same = F(sum(q*q for q in a)-n,n*(n-1))+F(sum(q*q for q in b)-m,m*(m-1))
            all_d[t,j] = {"TV":absolute(a,b,None),"E5":absolute(a,b,5),
                          "collision":same/2-F(sum(q*r for q,r in zip(a,b)),n*m)}
            if min(map(sum,values))>=10:
                all_d[t,j]["E10"] = absolute(a,b,10)
    for item in read(directory,"edges.csv"):
        for label,d in all_d[item["language"],int(item["edge"])].items():
            close(item[label],d)
    shifts = {(r["run"],r["language"]):r for r in read(directory,"shifts.csv")}
    actual = {}
    for r in read(directory,"forecasts.csv"):
        tag, t = r["run"],r["language"]
        typ = "TV" if tag in ("demoRaw","raw") else "E10" if tag in ("demo10","larger") else "E5"
        donors = r["donors"].split()
        assert t not in donors
        pred = [mean(all_d[k,j][typ] for k in donors) for j in range(36)]
        order = sorted(range(36),key=pred.__getitem__,reverse=True)
        assert pred[order[2]]>pred[order[3]]
        top = sorted(order[1:3] if tag=="dropFirst" else order[:3])
        assert r["peaks"]==" ".join(f"{j}=1/{len(top)}" for j in top)
        vals = [all_d[t,j]["collision" if tag=="collision" else typ] for j in range(36)]
        ref = [mean(vals[j] for j in top)-mean(vals)]
        for _ in range(35):
            vals = vals[1:]+vals[:1]
            ref.append(mean(vals[j] for j in top)-mean(vals))
        for j,d in enumerate(ref):
            close(shifts[tag,t][str(j)],d)
        assert sum(ref)==0 and ref.count(ref[0])==int(r["shifts_equal"])
        assert sum(d>ref[0] for d in ref)==int(r["shifts_higher"])
        actual[tag,t] = ref
    assert len(actual)==len(shifts)
    for summary in read(directory,"summary.csv"):
        tag = summary["run"]
        ids = [t for run,t in actual if tag==run]
        blocks = [[mean(actual[tag,k][j] for k in ids if coverage[k]==g)
                   for j in range(36)] for g in sorted({coverage[k] for k in ids})]
        close(summary["block_mean"],mean(a[0] for a in blocks))
        # Count equal-or-better rotations by subtracting from the best possible sum.
        # Prune branches only if losses already exceed the observed loss.
        losses = [[max(a)-v for v in a] for a in blocks]
        denom = lcm(*(x.denominator for a in losses for x in a))
        costs = [sorted(int(v*denom) for v in a) for a in losses]
        def count(pos, left):
            if left < 0:
                return 0
            if pos==len(costs):
                return 1
            total = 0
            for value in costs[pos]:
                if value>left:
                    break
                total += count(pos+1,left-value)
            return total
        observed = int(sum(a[0] for a in losses)*denom)
        assert count(0,observed)==int(summary["at_least"])
        assert count(0,observed-1)==int(summary["higher"])
    print("audited", len(all_d), "edges and", len(shifts)*36,"shift scores")


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
