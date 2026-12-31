"""Verify within-phrase order agreement. Python 3.9+, openpyxl.
Run without arguments to download in memory, or pass Allen.xlsx Owen.txt.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import combinations, groupby, permutations, product
from math import factorial, prod
from pathlib import Path
from statistics import mean
from urllib.request import urlopen

import openpyxl

FILE = "4954157/files/Allen%20et%20al%20-%20Proceedings%20B%20Supplementary%20Data%20-%20Raw%20Data.xlsx"
ALLEN = ("1d456235d846bc8f9a868ad6ff6da8ff99f45b2029bc124336577605de7c6358",
         ["https://zenodo.org/api/records/" + FILE + "/content",
          "https://zenodo.org/records/" + FILE + "?download=1"])
OWEN = ("fdd7f17acdcbf8ec47a98bedcbc6dcfddbd0fa66b5226a315bb414d8686e848d",
        ["https://ndownloader.figshare.com/files/17427080"])
EARLY = {"NC", "TO", "NI", "CI"}


def verified(path, source):
    digest, urls = source
    if path is not None:
        data = path.read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {path.name}, expected {digest}")
        return data
    errors = []
    for url in urls:
        try:
            with urlopen(url, timeout=45) as response:
                data = response.read()
            if sha256(data).hexdigest() == digest:
                return data
            errors.append("SHA-256 mismatch")
        except OSError as exc:
            errors.append(str(exc))
    raise RuntimeError(f"Download failed for {urls[0]} ({errors}). Supply both files offline.")


def allen(data):
    book = openpyxl.load_workbook(BytesIO(data), read_only=True, data_only=True)
    try:
        for year in range(2002, 2015):
            rows = iter(book[str(year)].values)
            if next(rows)[9] != "Sequence of units":
                raise ValueError(f"Unexpected header in {year}")
            for i, r in enumerate(rows, 2):
                units = [u for u in r[9:] if u is not None]
                if (r[0] != year or not r[3] or not r[1] or not units
                        or len(units) != r[6] or None in r[9:9 + len(units)]):
                    continue
                yield year, str(r[3]), tuple(str(u).strip() for u in units), i
    finally:
        book.close()


def owen(data):
    section = data.decode("utf8").split("**Theme sequences", 1)[0]
    for i, line in enumerate(section.splitlines(), 1):
        if "," in line:
            site, singer, _, _, *units = map(str.strip, line.split(","))
            yield site, singer, tuple(units), i


def signature(x, k):
    edges = Counter(x[i:i+k] for i in range(len(x) - k + 1))
    return x[:k-1], x[1-k:], tuple(sorted(edges.items()))


def determinant(a):
    """Bareiss elimination on a rooted Laplacian minor (positive pivots)."""
    previous = 1
    for i in range(len(a) - 1):
        pivot = a[i][i]
        for j in range(i + 1, len(a)):
            for h in range(i + 1, len(a)):
                a[j][h] = (pivot * a[j][h] - a[j][i] * a[i][h]) // previous
        previous = pivot
    return a[-1][-1] if a else 1


def orders(sig):
    """Count Euler trails by the directed tree formula, removing edge labels."""
    _, end, edges = sig
    out = Counter()
    for e, m in edges:
        out[e[:-1]] += m
    vertices = [v for v in out if v != end]
    index = {v: i for i, v in enumerate(vertices)}
    a = [[out[v] if v == w else 0 for w in vertices] for v in vertices]
    for e, m in edges:
        if e[:-1] != end and e[1:] != end:
            a[index[e[:-1]]][index[e[1:]]] -= m
    labeled = determinant(a) * factorial(out[end])
    labeled *= prod(factorial(out[v] - 1) for v in vertices)
    n, rem = divmod(labeled, prod(factorial(m) for _, m in edges))
    if rem or n < 1:
        raise ArithmeticError("Invalid trail count")
    return n


def agreement(a, b):
    """Each mapping holds one singer's row IDs by string."""
    matches = sum(len(a[x]) * len(b[x]) for x in a.keys() & b.keys())
    return Fraction(matches, sum(map(len, a.values())) * sum(map(len, b.values())))


def witness(g, singers, x):
    # Independently check a short example by permuting interior positions.
    options = {x[:1] + p + x[-1:] for p in permutations(x[1:-1])}
    other, = [y for y in options if y != x and signature(y, 2) == signature(x, 2)]
    print("witness", g, "N=2 observed", " ".join(x), "alternative (0 rows)", " ".join(other))
    for s, hist in singers.items():
        print(" ", s, "count", len(hist[x]), "row IDs", *hist[x])


def analyze(rows, k, collapse=False, bridge=False):
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for g, s, x, i in rows:
        if bridge:
            if g != "KI" and g not in EARLY:
                continue
            if not s.startswith(g):
                raise ValueError("Unexpected singer prefix")
            g = "pooled"
        if collapse:
            x = tuple(u for u, _ in groupby(x))
            if len(x) < 2:
                continue
        groups[g, signature(x, k)][s][x].append(i)

    shared = ambiguous = mixed = nrows = npairs = hits = hit_classes = 0
    ids, distinct_pairs = set(), set()
    scores, examples = [], []
    for (g, sig), singers in groups.items():
        if bridge:
            left = [s for s in singers if s.startswith("KI")]
            right = [s for s in singers if s[:2] in EARLY]
            pairs = list(product(left, right))
        else:
            pairs = list(combinations(singers, 2))
        n = orders(sig)
        ambiguous += n > 1
        if not pairs:
            continue
        shared += 1
        if bridge:
            common = set().union(*(singers[a].keys() & singers[b].keys() for a, b in pairs))
            hits += len(common)
            hit_classes += bool(common) and n > 1
        if n == 1:
            continue
        strings = set().union(*singers.values())
        if len(strings) > n:
            raise ArithmeticError("Too many observed orders")
        mixed += len(strings) > 1
        ids.update((g, s) for s in singers)
        nrows += sum(len(v) for hist in singers.values() for v in hist.values())
        npairs += len(pairs)
        distinct_pairs.update(pairs)
        obs = mean(agreement(singers[a], singers[b]) for a, b in pairs)
        scores.append((g, obs, Fraction(1, n)))
        if k == 2 and not collapse and not bridge and n == 2 and len(strings) == 1:
            x, = strings
            if all(a != b for a, b in zip(x, x[1:])):
                examples.append((g, singers, x))

    strata = {g for g, _ in ids}
    observed = mean(a for _, a, b in scores)
    uniform = mean(b for _, a, b in scores)
    print(k, len(groups), shared, ambiguous, len(scores), len(strata), len(ids),
          nrows, npairs, mixed, *(f"{v:.9f}" for v in map(float, (observed, uniform, observed-uniform))))
    if bridge:
        print("forced", shared-len(scores), "exact strings", hits, "unforced strings",
              hits-(shared-len(scores)), "eligible classes with hits", hit_classes,
              "distinct eligible pairs", len(distinct_pairs))
    elif k == 2:
        drops = [(mean(a-b for g, a, b in scores if g != omit), omit) for omit in strata]
        print("leave-one-stratum-out excess (omitted)",
              *(f"{float(v):.9f} ({g})" for v, g in (min(drops), max(drops))))
        if examples:
            witness(*min(examples, key=lambda item: len(item[2])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("allen", nargs="?", type=Path)
    parser.add_argument("owen", nargs="?", type=Path)
    args = parser.parse_args()
    if args.allen and not args.owen:
        parser.error("Supply both files or neither")
    a = list(allen(verified(args.allen, ALLEN)))
    o = list(owen(verified(args.owen, OWEN)))
    if len(o) != 3502:
        raise ValueError("Unexpected unit section length")
    print("k classes shared ambiguous eligible strata singers rows pairs mixed agreement uniform excess")
    for name, rows in [("Allen", a), ("Owen", o)]:
        print(name, len(rows), "input rows", len({(g,s) for g,s,_,_ in rows}), "stratum-singer IDs")
        for k in range(2, 7):
            analyze(rows, k)
        print(name, "collapsed")
        analyze(rows, 2, collapse=True)
    print("Owen Raoul vs pooled NC TO NI CI")
    analyze(o, 2, bridge=True)
    analyze(o, 3, bridge=True)
    run_check(o)


def run_check(o):
    def skeleton(x):
        return tuple(u for u, _ in groupby(x))

    def choices(x):
        lengths = defaultdict(Counter)
        for u, run in groupby(x):
            lengths[u][sum(1 for _ in run)] += 1
        n = orders(signature(skeleton(x), 2))
        for counts in lengths.values():
            n *= factorial(sum(counts.values())) // prod(factorial(m) for m in counts.values())
        return n

    ki = [x for g, s, x, i in o if g == "KI"]
    early = [x for g, s, x, i in o if g in EARLY]
    raw = set(ki) & set(early)
    left, right = [list(map(skeleton, side)) for side in (ki, early)]
    common = set(left) & set(right)
    print("KI and pooled rows", len(left), len(right), "collapsed singleton rows",
          sum(len(x) == 1 for x in left), sum(len(x) == 1 for x in right))
    by_site = [{x for g, _, x, _ in o if g == site} for site in EARLY]
    print("present at all five sites", len(raw.intersection(*by_site)))
    a, b = [{signature(x, 2) for x in side} for side in (left, right)]
    flexible = {sig for sig in a & b if orders(sig) > 1}
    misses = flexible - {signature(x, 2) for x in common}
    print("collapsed shared classes", len(a & b), "flexible", len(flexible),
          "flexible classes without exact matches", len(misses))
    print("collapsed original hits", len(set(map(skeleton, raw))))
    print("collapsed choices per exact hit", dict(sorted(Counter(
        orders(signature(x, 2)) for x in common).items())))
    print("fixed-run choices per original hit", dict(sorted(Counter(map(choices, raw)).items())))
    for x in sorted(raw):
        if choices(x) == 1:
            continue
        runs = [(u, len(list(group))) for u, group in groupby(x)]
        i, j = next((i, j) for i, j in combinations(range(len(runs)), 2)
                    if runs[i][0] == runs[j][0] and runs[i][1] != runs[j][1])
        runs[i], runs[j] = runs[j], runs[i]
        y = tuple(u for u, length in runs for _ in range(length))
        if choices(x) != 2 or signature(x, 2) != signature(y, 2):
            raise ValueError("Expected a unique run swap")
        print("run swap", " ".join(x), "->", " ".join(y),
              "preserves triplets", signature(x, 3) == signature(y, 3))


if __name__ == "__main__":
    main()
