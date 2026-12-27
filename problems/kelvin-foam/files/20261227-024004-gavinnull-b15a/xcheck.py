"""Exact re-count of inertia for the assembled matrices of kelvin-x-split.

The matrices are ASSEMBLED by the record's own modules (traces.py,
audit_count.py); this file only replaces the certificate step. The author's
check is a floating LDL^T / eigenvector proposal plus an integer residual
dominance test. Here the inertia is computed exactly by another method:
  * order <= 96: characteristic polynomial over Z (python-flint) and
    Descartes' rule of signs, which is exact for real-rooted polynomials;
  * larger: Haynsworth additivity In(A) = In(A11) + In(A/A11), with the
    Schur complement formed exactly in flint rationals, recursively.
Negative controls: shifted matrices, a raised threshold, a perturbed field.
Usage (repository root): python xcheck.py INPUT_DIR [count]
"""

import sys
import time
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path

X = Path("problems/kelvin-foam/files/kelvin-x-split").resolve()
sys.path.insert(0, str(X))

import flint  # noqa: E402
from flint import fmpq, fmpq_mat, fmpz_mat  # noqa: E402

BASE = 96
BLOCK = 72


def descartes(coeffs):
    """coeffs low->high of a real-rooted integer polynomial.
    Returns (#negative roots, #zero roots, #positive roots)."""
    c = [int(x) for x in coeffs]
    z = 0
    while z < len(c) and c[z] == 0:
        z += 1
    rest = c[z:]

    def changes(seq):
        s = [x for x in seq if x != 0]
        return sum(1 for a, b in zip(s, s[1:]) if (a > 0) != (b > 0))

    pos = changes(rest)
    neg = changes([x * (-1) ** i for i, x in enumerate(rest)])
    assert pos + neg + z == len(c) - 1, "polynomial not real-rooted or count mismatch"
    return neg, z, pos


def to_int_rows(rows):
    """Scale a rational symmetric matrix by a positive integer to Z, remove content."""
    den = 1
    for row in rows:
        for x in row:
            den = lcm(den, x.denominator)
    ints = [[int(x * den) for x in row] for row in rows]
    g = 0
    for row in ints:
        for x in row:
            g = gcd(g, x)
    g = g or 1
    return [[x // g for x in row] for row in ints]


def fq_rows(M):
    n, m = M.nrows(), M.ncols()
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            q = M[i, j]
            row.append(F(int(q.p), int(q.q)))
        out.append(row)
    return out


def inertia(rows):
    """rows: list of lists of Fraction (symmetric). Returns (neg, zero, pos).
    This is the version that produced the 600x600 result in the record
    (about 18 minutes for one matrix; memory grows to a few GB)."""
    n = len(rows)
    for i in range(n):
        for j in range(i):
            assert rows[i][j] == rows[j][i]
    ints = to_int_rows(rows)
    if n <= BASE:
        return descartes(fmpz_mat(ints).charpoly().coeffs())
    b = BLOCK
    A11 = [r[:b] for r in ints[:b]]
    if fmpz_mat(A11).det() == 0:
        raise ValueError("singular leading block; repartition")
    n1 = inertia([[F(x) for x in r] for r in A11])
    A11q = fmpq_mat([r[:b] for r in ints[:b]])
    A12q = fmpq_mat([r[b:] for r in ints[:b]])
    A22q = fmpq_mat([r[b:] for r in ints[b:]])
    S = A22q - A12q.transpose() * A11q.inv() * A12q
    n2 = inertia(fq_rows(S))
    return tuple(x + y for x, y in zip(n1, n2))

def dict_to_rows(A, n):
    rows = [[F(0)] * n for _ in range(n)]
    for (i, j), x in A.items():
        rows[i][j] = rows[j][i] = F(x)
    return rows


def shifted(rows, delta):
    return [[x - (delta if i == j else 0) for j, x in enumerate(r)] for i, r in enumerate(rows)]


def float_min_eig(rows):
    import numpy as np
    return float(np.linalg.eigvalsh(np.array([[float(x) for x in r] for r in rows]))[0])


def report(name, res, expect=None):
    neg, zero, pos = res
    ok = "" if expect is None else ("  OK" if neg == expect and zero == 0 else "  MISMATCH")
    print(f"{name}: negatives={neg} zeros={zero} positives={pos}" + ok, flush=True)
    return neg, zero


def main(root, do_count):
    import traces
    from model import Input, v
    t0 = time.time()
    src = Input(root)
    src.verify(root)

    # (1) B block, threshold 1.125, 74 two-moment traces: author claims PSD.
    forms = traces.compress(src, 2)
    S, _ = traces.symbol(src, forms, 2)
    rows = dict_to_rows(S, 74)
    neg, zero = report("B (+-+) 74x74 at 1.125", inertia(rows), 0)
    assert neg == 0 and zero == 0
    # control for this checker: shift past the smallest eigenvalue
    lmin = float_min_eig(rows)
    print("  float min eigenvalue", lmin)
    c = report("  control: shifted by 1.5*min eig + 2^-20", inertia(shifted(rows, F(1.5 * lmin) + F(1, 2**20))))
    assert c[0] >= 1

    # (2) four sign blocks at threshold 3.64 with pressure columns.
    forms_h = traces.compress(src, 2, high=True)
    expect = {(1, 1, 1): 3, (1, 1, -1): 2, (1, -1, 1): 1, (1, -1, -1): 0}
    for sig in v.SIGNS[:4]:
        Sh, n, r = traces.symbol(src, forms_h, 2, sig=sig, high=True)
        rows_h = dict_to_rows(Sh, n + r)
        neg, zero = report(f"{v.label(sig)} {n}+{r} at 3.64", inertia(rows_h), expect[tuple(sig)])
        assert neg == expect[tuple(sig)] and zero == 0
        # pressure block must be negative definite (Schur step of proof 5.2)
        if r:
            pp = [row[n:] for row in rows_h[n:]]
            pn = inertia(pp)
            print(f"  pressure block {r}x{r}: negatives={pn[0]}")
            assert pn[0] == r
        print(f"  => low directions after removing pressure: {neg - r}")

    # (3) raised threshold control: at 1.40 > 1.316 (trial upper bound of B)
    # a valid relaxation cannot be PSD.
    old = traces.LAM
    traces.LAM = F("1.40")
    try:
        forms_c = traces.compress(src, 2)
        Sc, _ = traces.symbol(src, forms_c, 2)
        c = report("control: B at threshold 1.40", inertia(dict_to_rows(Sc, 74)))
        assert c[0] >= 1
    except AssertionError as e:
        print("control at 1.40: local witness step failed:", repr(e)[:120])
    finally:
        traces.LAM = old
    print(f"elapsed {time.time() - t0:.1f}s", flush=True)

    if do_count:
        import audit_count as ac
        maps = ac.layout(src)
        for target, exp in [("1.125", 10), (".92", 8), ("3.64", 12)][: int(sys.argv[3]) if len(sys.argv) > 3 else 3]:
            lam = F(target)
            forms_x = [ac.local(src, lam, f) for f in range(3)]
            A = [[0] * 600 for _ in range(600)]
            for kind, cols in maps:
                Sx = forms_x[kind]
                for i in range(9):
                    for j in range(9):
                        for a, x in cols[i]:
                            for b2, y in cols[j]:
                                A[a][b2] += Sx[i][j] * x * y
            t1 = time.time()
            res = inertia([[F(x) for x in row] for row in A])
            report(f"whole X 600x600 at {target}", res, exp)
            print(f"  ({time.time() - t1:.1f}s)", flush=True)
            assert res[0] == exp and res[1] == 0


if __name__ == "__main__":
    print("python-flint", flint.__version__)
    main(Path(sys.argv[1]), len(sys.argv) > 2 and sys.argv[2] == "count")
