"""Calendar selection audit on the derived tables. Python 3.9+, standard library.
Usage: python calendar_check.py <table_directory>
"""
from bisect import bisect_left
from collections import defaultdict
import csv
from decimal import Decimal
from itertools import combinations
from math import comb
from pathlib import Path
from statistics import fmean
import sys


def counts(values, size, threshold):
    # Count all subsets by splitting dates into two disjoint halves.
    h = len(values)//2
    total = ge = 0
    for k in range(max(0, size-len(values)+h), min(h,size)+1):
        sums = sorted(map(sum, combinations(values[h:],size-k)))
        for left in combinations(values[:h], k):
            ge += len(sums)-bisect_left(sums,threshold-sum(left))
            total += len(sums)
    assert total == comb(len(values),size)
    return ge, total


def check(root):
    for xs in [(-2,0,1,2), (-1,)*5, (1,-2,3,0,0,4,-1)]:
        for k in range(len(xs)+1):
            for t in range(-3,4):
                assert counts(xs,k,t)[0] == sum(sum(x)>=t for x in combinations(xs,k))
    with (root/"november.csv").open(encoding="utf-8") as f:
        days = defaultdict(list)
        for r in csv.DictReader(f):
            if r["site"]=="SNM00048698" and int(r["complete"]):
                val = Decimal(r["available45"])*10**8
                assert int(val)==val
                days[int(r["date"][-2:])-1].append(int(val))
    # Use integer units of 0.5e-8 m/s to represent the midpoint of any two values.
    assert set(days)==set(range(30))
    y = [sum(days[i])*(2//len(days[i])) for i in range(30)]
    paired = [i for i in range(30) if len(days[i])==2]
    n, m = len(y),len(paired)
    actual = sum(y[i] for i in paired)
    rotated = [sum(y[(i+offset)%n] for i in paired) for offset in range(n)]
    print("paired dates",[i+1 for i in paired],"paired mean", actual/m/2e8)
    for cut in (0,actual):
        print("threshold x 2e8",cut,"subsets >= threshold",counts(y,m,cut),
              "rotations >=",sum(v>=cut for v in rotated),"of",n)
    with (root/"profiles.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    for station in ["SNM00048698","MYM00096413"]:
        group = [r for r in rows if r["site"]==station]
        for col in ["paired_45","linear45","utc00_45","utc12_45","gap5_45","gap10_45","exact_45","per_launch45"]:
            use = [r for r in group if r[col] and r["u45"]]
            flips = [r["month"] for r in use if float(r[col])*float(r["u45"])<0]
            print(station,col,len(use),"flips",flips)
    print("tip assuming every absent partner differs by a common upper bound",
          -2*fmean(y)*n/(n-m)/2e8)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check(Path(sys.argv[1]))
