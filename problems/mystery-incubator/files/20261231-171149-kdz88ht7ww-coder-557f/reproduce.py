"""Reproduce the M056~f consensus analysis from the original ATF bytes."""
import argparse
import hashlib
import re
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import NamedTuple

SHA256 = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
LEFT = ("N01", "N08B", "N14", "N34")
RIGHT = ("N01", "N14", "N39B")
NAMES = "L01 L08B L14 L34 R14 R39B"


class Row(NamedTuple):
    face: str
    block: int
    raw: str
    signs: str
    quantity: str

    @property
    def end(self):
        return re.sub(r"[#?!]", "", self.signs.split()[-1]) if self.signs else ""

    @property
    def marked(self):
        return bool(re.search(r"[#?!xX\[\]<>]", self.signs + self.quantity))


def read_atf(path):
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != SHA256:
        raise SystemExit(f"SHA-256 mismatch: {digest}, expected {SHA256}")
    docs = {}
    active = False
    for line in data.decode("utf-8").splitlines():
        if line.startswith("&"):
            pid = line[1:8]
            bucket = int.from_bytes(hashlib.sha256(pid.encode()).digest()[:4], "big") % 100
            active = bool(re.fullmatch(r"P\d{6}", pid)) and bucket < 80
            if active:
                assert pid not in docs
                docs[pid] = []
                face, block = "", 0
        elif active:
            if line.startswith(("@", "$")):
                block += 1
                if line.startswith("@") and not line.startswith("@column"):
                    face = line[1:].strip()
            elif line[:1].isdigit():
                signs, _, quantity = line.partition(" ")[2].partition(",")
                docs[pid].append(Row(face, block, line.strip(), signs.strip(), quantity.strip()))
    print("SHA-256", digest, "tablets in buckets 0-79", len(docs))
    assert len(docs) == 1257
    return docs


def counts(row, allowed):
    total = Counter()
    for token in re.sub(r"[#?!]", "", row.quantity).split():
        m = re.fullmatch(r"(\d+)\((N\w+)\)", token)
        if not m or m[2] not in allowed:
            return None
        total[m[2]] += int(m[1])
    return total or None


def equation(run, target):
    parts = [counts(row, LEFT) for row in run]
    right = counts(target, RIGHT)
    if not all(parts) or not right:
        return None
    left = sum(parts, Counter())
    return tuple(left[k] for k in LEFT) + (-right["N14"], -right["N39B"], right["N01"])


def select(docs):
    """Collect whole runs before filtering damage, so no truncated suffix can enter."""
    strict, flagged, split = {}, {}, {}
    tally = Counter()
    for pid, rows in docs.items():
        i = 0
        while i < len(rows):
            row = rows[i]
            i += 1
            if "M056~f" not in row.signs:
                continue
            if row.face != "obverse" or row.end != "M056~f" or not row.quantity:
                print(pid, row.face, "excluded (face, nonterminal or empty)", row.raw)
                tally["other"] += 1
                continue
            run = [row]
            while (i < len(rows) and rows[i].block == row.block
                   and rows[i].end == "M056~f" and rows[i].quantity):
                run.append(rows[i])
                i += 1
            target = rows[i] if i < len(rows) and rows[i].block == row.block else None
            raw = " / ".join(r.raw for r in run)
            if not target or target.end not in ("M288", "M286") or not target.quantity:
                print(pid, "no target", raw, "=>", target.raw if target else "boundary")
                tally["no target"] += 1
                continue
            eq = equation(run, target)
            if target.end == "M286":
                status = "excluded M286"
            elif eq is None:
                status = "incomplete or unsupported"
            elif any(r.marked for r in run + [target]):
                status = "flagged"
                flagged[pid] = eq
            else:
                status = "strict"
                assert pid not in strict
                strict[pid] = eq
                if len(run) > 1:
                    split[pid] = [equation([r], target) for r in run]
            tally[status] += 1
            print(pid, status, raw, "=>", target.raw, eq)
    print("Selection (runs or other individual rows)", dict(tally))
    return strict, flagged, split


def calibration(rows):
    print("\nP008753 numbered lines")
    for row in rows:
        print(row.face, row.raw)
    header, a, b, total = rows
    assert not header.quantity and [r.face for r in rows] == ["obverse"] * 3 + ["reverse"]
    assert [r.signs for r in rows[1:]] == ["M041 M297~b", "M001~b M297~b", "M297~b"]
    assert not any(r.marked for r in rows[1:])
    x, y, z = [counts(r, ("N01", "N39B")) for r in rows[1:]]
    diff = x + y
    diff.subtract(z)
    q = Fraction(-diff["N01"], diff["N39B"])
    print("Assuming reverse total and shared scale: R39B =", q)
    return (0, 0, 0, 0, 0, diff["N39B"], -diff["N01"])


def positive(forms):
    """Fourier-Motzkin on affine forms > 0, with constants last."""
    while forms and len(forms[0]) > 1:
        lower, upper, rest = [], [], []
        for c, *tail in forms:
            if c:
                (lower if c > 0 else upper).append([v / abs(c) for v in tail])
            else:
                rest.append(tail)
        # Every lower bound must be strictly below every upper bound.
        forms = rest + [[a + b for a, b in zip(l, u)] for l in lower for u in upper]
    return all(row[0] > 0 for row in forms)


def solve(rows):
    """Return a positive point, the rank of a positive family, or a rejection reason."""
    matrix = [list(map(Fraction, row)) for row in rows]
    pivots = {}
    for col in range(6):
        k = len(pivots)
        j = next((i for i in range(k, len(matrix)) if matrix[i][col]), None)
        if j is None:
            continue
        matrix[k], matrix[j] = matrix[j], matrix[k]
        pivot = matrix[k] = [v / matrix[k][col] for v in matrix[k]]
        for i, row in enumerate(matrix):
            if i != k and row[col]:
                matrix[i] = [a - row[col] * b for a, b in zip(row, pivot)]
        pivots[col] = k
    rank = len(pivots)
    if any(row[-1] for row in matrix[rank:]):
        return "inconsistent"
    if rank == 6:
        point = tuple(row[-1] for row in matrix[:rank])
        return point if min(point) > 0 else "nonpositive " + show(point)
    free = [j for j in range(6) if j not in pivots]
    forms = [[-row[j] for j in free] + [row[-1]] for row in matrix[:rank]]
    forms += [[Fraction(i == j) for j in free] + [Fraction(0)] for i in free]
    return rank if positive(forms) else "infeasible family"


def show(model):
    if isinstance(model, tuple):
        return " ".join(map(str, model))
    if isinstance(model, int):
        return f"positive family, rank {model}"
    return model


def residual(eq, point):
    return sum(a * x for a, x in zip(eq, point)) - eq[-1]


def analyze(label, equations, fixed=(), loo=False):
    print("\n", label, NAMES)
    fits = []
    stats = Counter()
    for n in range(len(equations) + 1):
        for ids in combinations(equations, n):
            model = solve([*fixed, *(equations[i] for i in ids)])
            if isinstance(model, str):
                stats["nonpositive" if model.startswith("nonpositive") else model] += 1
                if n == len(equations) or (n == len(equations) - 1 and loo):
                    print("omit", sorted(equations.keys() - set(ids)), model)
            else:
                stats["point" if isinstance(model, tuple) else "family"] += 1
                fits.append((set(ids), model))
    print(sum(stats.values()), "subsets", dict(stats))

    def best(pool):
        # A leave-one-out search reuses exactly the subsets without the held row.
        eligible = [(pool - ids, m) for ids, m in fits if ids <= pool]
        misses = min(len(out) for out, _ in eligible)
        return [(out, m) for out, m in eligible if len(out) == misses]

    winners = best(set(equations))
    for out, model in winners:
        print(f"{len(equations)-len(out)}/{len(equations)}", "omit", sorted(out), show(model))
        if isinstance(model, tuple):
            print("L-R", " ".join(f"{i}={residual(eq, model)}" for i, eq in equations.items()))
    if loo:
        for i in equations:
            pool = equations.keys() - {i}
            for out, model in best(pool):
                delta = residual(equations[i], model) if isinstance(model, tuple) else "family"
                print("LOO", i, f"{len(pool)-len(out)}/{len(pool)}", "omit", sorted(out),
                      show(model), "held L-R", delta)
    return winners


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atf", type=Path)
    docs = read_atf(parser.parse_args().atf)
    strict, flagged, split = select(docs)
    assert len(strict) == 8 and len(flagged) == 3
    anchor = [calibration(docs["P008753"])]
    rivals = analyze("Unconstrained by P008753", strict, loo=True)
    for _, model in rivals:
        print(show(model), "P008753 obverse minus reverse", residual(anchor[0], model))
    [(out, point)] = analyze("With P008753", strict, anchor, loo=True)
    assert out == {"P008766"} and isinstance(point, tuple)
    for pid, eq in flagged.items():
        print("Flagged", pid, "L-R", residual(eq, point))
    analyze("Including readable flagged M288, no anchor", {**strict, **flagged})
    reduced = strict.copy()
    del reduced["P008805"]
    analyze("Exclude M341 M288, no anchor", reduced)
    analyze("Exclude M341 M288, with anchor", reduced, anchor)
    for pid, parts in split.items():
        for n, eq in enumerate(parts, 1):
            print(pid, "part", n, "pooled model L-R", residual(eq, point))
            analyze(f"{pid} part {n} alone, no anchor", {**strict, pid: eq})
            analyze(f"{pid} part {n} alone, with anchor", {**strict, pid: eq}, anchor)


if __name__ == "__main__":
    main()

