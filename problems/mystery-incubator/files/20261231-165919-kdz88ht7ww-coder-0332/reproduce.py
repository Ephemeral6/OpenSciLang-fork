"""Reproduce exact arithmetic with Python 3.9+ and a user-supplied CDLI ATF export.
No transcript, remote calls or external packages required in this program.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import hashlib
import re

DIGEST = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
IDS = ("P008908", "P008844", "P008845", "P008848")
I = (0, 1, 2)
STANDARD = (10, 100, 1000, 2, 12, 120, 360, 1)


def load(path):
    blob = path.read_bytes()
    if hashlib.sha256(blob).hexdigest() != DIGEST:
        raise ValueError("ATF SHA-256 mismatch")
    selected = {}
    for block in re.split(r"(?m)^&", blob.decode("utf-8")):
        pid = block[:7]
        if pid not in IDS:
            continue
        assert pid not in selected
        selected[pid] = block
    assert set(selected) == set(IDS)
    return selected


def read(block, face, expected, labels):
    part = block.split("@" + face)[1].split("@reverse")[0]
    result, lines, marked = [], [], []
    for line in part.splitlines():
        if not re.match(r"^\d", line):
            continue
        signs, qty = line.split(",", 1)
        if not qty.strip():
            continue
        number = int(signs.split(".")[0])
        if number in labels:
            assert signs.split()[-1] == "M288"
        v = Counter()
        for word in qty.split():
            n, k, damage = re.fullmatch(r"(\d+)\(N(\w+)\)(#?)", word).groups()
            v[k] += int(n)
            if damage:
                marked.append((number, k))
        result.append(v)
        lines.append(number)
    assert lines == expected, lines
    print(block[:7], face, "lines", lines, "marked numeral places", marked)
    return result


def equation(left, right, intercept=False):
    # left = right + b. Left N01 alone is the normalization.
    assert set(left) <= {"01", "14", "23", "51"}
    assert set(right) <= {"01", "14", "45", "34", "39B", "24"}
    assert right["39B"] == 2 * right["24"]
    row = [left[k] for k in ("14", "23", "51")]
    row.extend(-right[k] for k in ("01", "14", "45", "34", "24"))
    if intercept:
        row.append(-1)
    return row + [-left["01"]]


def rref(rows):
    # Return classification, a particular solution, and a nullspace basis.
    m = [list(map(Q, row)) for row in rows]
    n = len(m[0]) - 1
    assert all(len(row) == n + 1 for row in m)
    pivots = []
    for j in range(n):
        i = len(pivots)
        k = next((h for h in range(i, len(m)) if m[h][j]), None)
        if k is None:
            continue
        m[i], m[k] = m[k], m[i]
        m[i] = [x / m[i][j] for x in m[i]]
        for h, row in enumerate(m):
            if h != i and row[j]:
                m[h] = [x - row[j]*y for x, y in zip(row, m[i])]
        pivots.append(j)
    if any(row[-1] for row in m[len(pivots):]):
        return "inconsistent", (), ()
    x = [Q(0)] * n
    for j, row in zip(pivots, m):
        x[j] = row[-1]
    basis = []
    for k in set(range(n)) - set(pivots):
        v = [Q(0)] * n
        v[k] = Q(1)
        for j, row in zip(pivots, m):
            v[j] = -row[k]
        basis.append(tuple(v))
    if basis:
        return "free", tuple(x), tuple(basis)
    status = "positive" if min(x[:8]) > 0 else "nonpositive"
    return status, tuple(x), ()


def show(x):
    return "(" + ", ".join(map(str, x)) + ")"


def residual(row, x):
    assert len(row) == len(x) + 1
    return sum(u*v for u, v in zip(row, x)) - row[-1]


# Published coefficient matrix. Last column is RHS. Extra rows below are
# arithmetic controls only. They cannot authenticate the CDLI transcription.
MATRIX = [
    [6, 2, 0, -2, -2, -2,  0,  0, -8],
    [3, 1, 0,  0, -1, -1,  0,  0, -2],
    [1, 1, 0, -5, -9,  0,  0,  0, -8],
    [5, 4, 1, -2, -1,  0, -4,  0, -6],
    [7, 9, 0,  0, -1, -2, -2, -1, -3],
    [0, 1, 0, -3, -8,  0,  0,  0, -2],
    [0, 0, 0, -1,  0,  0,  0, -1, -3],
    [0, 1, 1, -2, -2,  0, -3,  0, -8],
]


def matrix_inputs():
    def unpack(row):
        d, h, t, r, g, m, l, f, rhs = row
        left = Counter({"01": -rhs, "14": d, "23": h, "51": t})
        right = Counter({"01": -r, "14": -g, "45": -m, "34": -l, "39B": -2*f, "24": -f})
        return [left, right]
    a = sum([unpack(row) for row in MATRIX[:3]], [])
    b = sum([unpack(row) for row in MATRIX[3:6]], [])
    c = unpack([0, 0, 0, -3, 0, 0, 0, 0, -6]) + unpack(MATRIX[6])
    d = unpack(MATRIX[7]) + [Counter({"14": 1})]
    back = unpack([3, 5, 2, -5, 0, 0, -7, -1, -1])
    return a, b, c, d, back


def family(rows, reverse):
    status, x, basis = rref(rows[:7])
    assert status == "free" and len(basis) == 1
    # Parameterize by d, the first left weight, instead of the pivot order.
    slope = tuple(z/basis[0][0] for z in basis[0])
    origin = tuple(u-x[0]*v for u, v in zip(x, slope))
    print("rank", len(x)-len(basis), "first seven:", show(origin), "+ d times", show(slope))
    assert origin == (0, 20, 200, 2, 2, 20, 70, 1)
    assert slope == (1, 8, 80, 0, 1, 10, 29, 0)
    for tag, row in zip(("8848 o2-o3", "8844 left back-front", "8844 right back-front"),
                        [rows[7]] + reverse):
        const = residual(row, origin)
        linear = sum(a*b for a, b in zip(row[:-1], slope))
        assert (const, linear) == (10, -1)
        print(tag, "residual", const, "-", -linear, "* d")
    print("The three checks provide only one rank increment conditional on the seven rows.")



def main(path):
    if path is None:
        print("MATRIX ONLY. Recomputing published arithmetic without checking the ATF.")
        a, b, c, d, back = matrix_inputs()
    else:
        print("SOURCE MODE. Checking ATF digest and selected lines against the published coefficients.")
        tabs = load(path)
        a, b, c, d = [read(tabs[pid], "obverse", numbers, labels)
                      for pid, numbers, labels in zip(
                          IDS, [list(range(2, 8)), list(range(1, 7)), [2, 3, 4, 5], [2, 3, 4, 5]],
                          [[3, 5, 7], [2, 4, 6], [3, 5], [3, 4]])]
        back = read(tabs[IDS[1]], "reverse", [1, 2], [2])
        ma, mb, mc, md, mz = matrix_inputs()
        for actual, expected in zip((a, b, c, d[:3], back), (ma, mb, mc, md, mz)):
            assert len(actual) == len(expected)
            for u, v in zip(actual, expected):
                assert +u == +v
        print("Source coefficient check passed.")
    print("Order: left N14,N23,N51; right N01,N14,N45,N34,(2 N39B + N24); optional b")
    print("Equation rows finish with RHS. Positivity tests the eight weights only.")

    def design(pa=I, pb=I, swap=False, mode="first", intercept=False, both=False):
        rows = [equation(s[2*j], s[2*k+1], intercept)
                for s, perm in ((a, pa), (b, pb)) for j, k in enumerate(perm)]
        if mode != "six+back":
            rows.append(equation(c[2], c[1 if swap else 3], intercept))
            if both:
                rows.append(equation(c[0], c[3 if swap else 1], intercept))
        if mode in ("six+back", "seven+back"):
            # Check each column separately. Reverse minus obverse in both.
            for j in (0, 1):
                def column(q):
                    return equation(q, Counter()) if j == 0 else [-v for v in equation(Counter(), q)]
                r = column(back[j])
                for q in b[j::2]:
                    r = [u-v for u, v in zip(r, column(q))]
                if intercept:
                    r.insert(-1, 0)
                rows.append(r)
        else:
            target = {"first": d[1], "second": d[2], "merged": d[1]+d[2]}[mode]
            rows.append(equation(d[0], target, intercept))
        return rows

    def search(mode, swaps=False, intercept=False, both=False):
        counts, hits = Counter(), []
        for pa, pb, swapped in product(permutations(I), permutations(I), (False, True) if swaps else (False,)):
            status, x, _ = rref(design(pa, pb, swapped, mode, intercept, both))
            counts[status] += 1
            if status == "positive":
                hits.append((pa, pb, swapped, x))
        print(mode, "swap enabled", swaps, "b enabled", intercept, "both 8845 pairs", both,
              sum(counts.values()), dict(counts))
        for pa, pb, swapped, x in hits:
            print("  zero-based permutations", pa, pb, "swapped", swapped, show(x))
        return counts, hits

    rows = design()
    assert rows == MATRIX
    family(rows, design(mode="six+back")[-2:])
    for i, row in enumerate(rows, 1):
        print("equation", i, show(row))
    status, x, basis = rref(rows)
    assert status == "positive" and x == STANDARD and not basis
    print("rank 8, original order", show(x))
    reverse = design(mode="six+back")[-2:]
    print("reverse checks", *map(show, reverse))
    for mode in ("first", "second", "merged"):
        counts, hits = search(mode)
        assert counts["positive"] == (0 if mode == "second" else 1)
        for _, _, _, weights in hits:
            print("  reverse minus front", show([residual(r, weights) for r in reverse]))
        search(mode, swaps=True, both=True)
    controls = [equation(c[0], c[1]), equation(c[2], c[3])] + [
        equation(d[0], target) for target in (d[1], d[2], d[1]+d[2])]
    _, hits = search("six+back")
    assert len(hits) == 2
    for _, _, _, weights in hits:
        print("  residuals: 8845 pairs 1,2; 8848 first,second,merged",
              show([residual(r, weights) for r in controls]))
    counts, hits = search("seven+back", swaps=True)
    assert counts == {"positive": 1, "inconsistent": 71} and hits[0][-1] == STANDARD
    status, origin, basis = rref(design(intercept=True))
    assert status == "free" and len(basis) == 1 and basis[0][-1] == 1
    print("eight equations with constant:", show(origin), "+ b times", show(basis[0]))
    back_affine = design(mode="seven+back", intercept=True)[-2:]
    for check in back_affine + [equation(c[0], c[1], True)]:
        assert rref(design(intercept=True)+[check])[1] == STANDARD + (0,)
        assert not rref(design(intercept=True)+[check])[2]
    print("Adding either reverse check or marked 8845 pair forces b=0 in original order.")
    search("seven+back", swaps=True, intercept=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("atf", type=Path, nargs="?")
    parser.add_argument("--matrix", action="store_true", help="Check arithmetic only, without ATF.")
    args = parser.parse_args()
    if bool(args.atf) == args.matrix:
        parser.error("Supply either an ATF file or --matrix")
    main(args.atf)

