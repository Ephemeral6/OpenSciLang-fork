"""Independent aggregate check of ratings.json using rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json
from collections import Counter
from statistics import mean


def reread(block, advice, access):
    chosen = [v for v in block["rows"].values() if v["advice"]==advice and v["access"]==access]
    assert len(chosen)==1
    ratings = chosen[0]["ratings"]
    levels=[]
    for s in ratings:
        assert len(s["rows"])==4
        levels.append(sum(F(v["extra"],v["before"]*4) for v in s["rows"]))
        assert abs(float(levels[-1])-s["mean"]) < 1.e-12
    return levels[0],levels[1],levels[1]-levels[0]


def paired(diffs):
    # A reassignment is at least as extreme iff the sum of the contrasts it
    # reverses is non-positive. Accumulate exact subset sums in two halves.
    from bisect import bisect_right
    mid = len(diffs)//2
    def totals(values):
        return sorted(sum(x for x, keep in zip(values, flags) if keep)
                      for flags in product([0,1],repeat=len(values)))
    right = totals(diffs[mid:])
    count = sum(bisect_right(right,-x) for x in totals(diffs[:mid]))
    return count


def main():
    raw = json.loads(Path("ratings.json").read_text(encoding="utf-8"))
    changes=[]
    for key,block in raw["blocks"].items():
        ds=[]
        for arm in ("lesson","ablated"):
            a = reread(block,arm,1)
            b = reread(block,arm,0)
            ds.append(a[2]-b[2])
            assert abs(float(ds[-1])-block["contrasts"][arm]) < 1.e-12
        changes.extend(ds)
        print(key,*("%.7f"%v for v in (*ds,mean(ds))))
    test = raw["test"]
    assert paired(changes)==test["greater_or_equal"]
    assert len(changes)==16 and test["allocations"]==2**16
    assert abs(float(mean(changes))-test["estimate"]) < 1.e-12
    print("verified", test)
    for arm in ("lesson","ablated","all"):
        for access in (0,1):
            print(arm,access,raw["stats"][f"{arm}/{access}"])
    print("second difference",raw["final_difference"])
    print("audit", raw["audit"])
    print("collection",raw["collection_range"])
    # Independent hand cases include ties and negative effects.
    assert paired([F(1), F(0), F(-1)])==6
    assert paired([F(2), F(1)])==1
    assert paired([F(-1)])==2
    print("leave-one-block-out range", *[float(f([mean(changes[:i]+changes[i+2:])
          for i in range(0,16,2)])) for f in (min,max)])


if __name__=="__main__":
    main()
