"""Two counterfactuals. Only the role draws or the whole ten-set is resampled."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import sys
from describe import read, write


@lru_cache(None)
def hyper(d, g, b):
    # Sample b distinct assignments from d of which g pass.
    return sum(comb(g, j)*comb(d-g, b-j) for j in range(b//2+1, b+1))


def calculate(folder, out):
    output = []
    for o in range(1, 5):
        data = read(folder/f"hist{o}.csv")
        for m in range(2, 9):
            d = comb(10, m)
            group = [r for r in data if int(r["m"]) == m]
            assert len(group) == 79
            probs = [F(int(r["both"]), int(r["splits"])) for r in group]
            masses = [F(0)]*(d+1)
            for r in group:
                series = list(map(int, r["distribution"].split()))
                for g, count in enumerate(series):
                    masses[g] += F(count, 79*int(r["sets"]))
            assert sum(masses) == 1
            assert all(p != F(1, 2) for p in probs)
            for b in range(1, 46, 2):
                distinct = sum(x*hyper(d, g, b) for g, x in enumerate(masses))/comb(d, b)
                redraw = ""
                if b <= 7:
                    redraw = sum(sum(comb(b, j)*p**j*(1-p)**(b-j)
                                     for j in range(b//2+1, b+1)) for p in probs)/79
                if b == 1:
                    assert distinct == redraw == sum(probs)/79
                output.append(dict(origin=o, m=m, votes=b, distinct=distinct, redraw=redraw,
                                   above_half=sum(p > F(1, 2) for p in probs)))
        for b in range(1, 46, 2):
            group = [u for u in output if u["origin"] == o and u["votes"] == b]
            for key in (["distinct", "redraw"] if b <= 7 else ["distinct"]):
                top = max(r[key] for r in group)
                w = [r["m"] for r in group if r[key] == top]
                assert len(w) == 1
                if b <= 7:
                    print(o, b, key, w, float(group[4][key]-group[3][key]))
                if key == "distinct" and b >= 5:
                    assert w == [6]
    write(out, "alternatives", output)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    calculate(*map(Path, sys.argv[1:3]))
