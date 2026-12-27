"""Independent data join and lower bounds for four-chip counts.
Usage: python verify.py WCS-Data-20110316.zip rectangles.csv [--lp]
The default check uses only the standard library. --lp optionally asks SciPy
for dual weights in all positive-gap cases and checks them by integer arithmetic.
"""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import lcm
from pathlib import Path
from zipfile import ZipFile


def load(path):
    checksum = "6708e7edf8ee7fa65977b545bc8cb28b0918e8ab235d21527f140e4d95aae19a"
    if sha256(path.read_bytes()).hexdigest() != checksum:
        raise ValueError("Unexpected WCS archive")
    with ZipFile(path) as z:
        def read(name):
            raw = z.read("WCS-Data-20110316/"+name+".txt")
            return csv.reader(raw.decode("utf-8").splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)
        labels = defaultdict(set)
        dictionary = read("dict")
        next(dictionary)
        for i, _, word, code in dictionary:
            labels[i, code].add(word)
        usable = {key for key, words in labels.items()
                  if key[1] not in ("", "??") and len(words) == 1
                  and words.isdisjoint({"unknown", "unclear", "??", "blank"})}
        coords = {num: pos for num, _, col, pos in read("chip") if col != "0"}
        by_lang = defaultdict(lambda: defaultdict(dict))
        valid = 0
        for lang, person, chip, term in read("term"):
            if chip not in coords:
                continue
            row = by_lang[int(lang)][person]
            assert coords[chip] not in row
            row[coords[chip]] = term if (lang, term) in usable else None
            valid += row[coords[chip]] is not None
    assert valid == 793108 and len(by_lang) == 110
    return by_lang


def compact(h, n):
    """Independent symmetric form of the six lower bounds in the paper."""
    vectors = [tuple(c[t] for c in h) for t in set().union(*h)]
    base = 4*n - sum(min(t[i], t[i-1]) for i in range(4) for t in vectors)
    at_least_two = 2*(n-sum(map(min, vectors)))
    bounds = []
    for i in range(4):
        value = 3*n
        for t in vectors:
            a, b, c, d = t[i:]+t[:i]
            value -= min(a, b, d) + min(b+d, c+min(t))
        bounds.append(value)
    return base, at_least_two, max(bounds)


def dual_certificate(hist, optimum):
    # Assign a dual weight to each (corner, label). Every possible row must
    # receive total weight <= its true cost. Their histogram-weighted sum must
    # equal the claimed optimum. Only the search for weights uses floats.
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    tokens, weights, sets = [], [], []
    for h in hist:
        start = len(tokens)
        for k in sorted(h):
            tokens.append(k)
            weights.append(h[k])
        sets.append(range(start, len(tokens)))
    rows = list(product(*sets))
    costs = [sum(tokens[r[i]] != tokens[r[i-1]] for i in range(4)) for r in rows]
    matrix = csr_matrix((np.ones(4*len(rows)), np.asarray(rows).ravel(),
                         np.arange(0, 4*len(rows)+1, 4)), shape=(len(rows), len(tokens)))
    sol = linprog(-np.asarray(weights), A_ub=matrix, b_ub=costs, method="highs-ds",
                  bounds=(None, None))
    if not sol.success:
        raise RuntimeError(sol.message)
    u = [Fraction(float(x)).limit_denominator(10000) for x in sol.x]
    scale = lcm(*(x.denominator for x in u))
    v = [int(x*scale) for x in u]
    assert all(v[a]+v[b]+v[c]+v[d] <= scale*cost
               for (a,b,c,d), cost in zip(rows, costs))
    assert sum(x*y for x,y in zip(v, weights)) == scale*optimum
    return scale, len(rows)


def verify(path, csv_path, lp):
    data = load(path)
    saved = {}
    with csv_path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            key = (int(row["language"]), row["chips"])
            assert key not in saved
            saved[key] = row
    count = positive = nrows = sides = 0
    denominators = Counter()
    for lang, people in sorted(data.items()):
        for top in "BCDEFGH":
            for x in range(1, 41):
                y = x % 40 + 1
                bottom = chr(ord(top)+1)
                positions = [top+str(x), top+str(y), bottom+str(y), bottom+str(x)]
                tuples = [tuple(p[pos] for pos in positions) for p in people.values()]
                tuples = [r for r in tuples if None not in r]
                m = len(tuples)
                if m < 10:
                    continue
                count += 1
                result = saved.pop((lang, "-".join(positions)))
                h = [Counter(v) for v in zip(*tuples)]
                base, g0, g1 = compact(h, m)
                opt = max(base, g0, g1)
                observed = sum(len(set([r[i-1], r[i]]))-1 for r in tuples for i in range(4))
                assert m == int(result["n"]) and observed == int(result["observed"])
                assert (base, opt-base) == (int(result["base"]), int(result["extra"]))
                assert int(g1 > max(base,g0)) == int(result["side_required"])
                assert observed >= opt and observed-base == int(result["excess"])
                sides += int(g1 > max(base,g0))
                if opt > base:
                    positive += 1
                    if lp:
                        scale, size = dual_certificate(h, opt)
                        denominators[scale] += 1
                        nrows += size
        if lang % 20 == 0:
            print("through", lang, "squares", count, "positive", positive, flush=True)
    assert not saved
    print("checked", count, "positive", positive, "orientation needed", sides)
    if lp:
        print("certificates by denominator", dict(denominators), "inequalities", nrows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("rectangles", type=Path)
    parser.add_argument("--lp", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Please run without -O")
    verify(args.archive, args.rectangles, args.lp)
