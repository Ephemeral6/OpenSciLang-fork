"""External value comparisons, error bounds and wrong-coefficient controls."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
import mpmath as mp
from flint import ctx, arb as R

from moments import gram
from roots import save
from series import neel, stripe, rat, rectangle, gamma_constants


LEVELS = [(180, 14, 3, 6, 6), (300, 32, 6, 12, 11), (480, 55, 11, 23, 22)]


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def fmt(v):
    return v.str(35, radius=True)


def check_values(prior, out):
    cases = []
    for line in read(prior/"near.csv"):
        cases.append((line["side"], line["epsilon"], "loss", line["delta"]))
    for line in read(prior/"magnetization.csv"):
        cases.append((line["side"], line["g"], "magnetization", line["refined"]))
    assert len(cases) == 54
    rows = []
    for side, x, what, old in cases:
        row = dict(side=side, input=x, variable=what, previous=old)
        boxes = []
        for i, (prec, k, q, r, b) in enumerate(LEVELS):
            ctx.prec = prec
            half = R(1)/2
            e = R(x) if what == "loss" else abs(R(x)-half)
            v = neel(e, k, q, r) if side == "N" else stripe(e, b)
            if what == "magnetization":
                v = half-v
            assert all(v.overlaps(prev) for prev in boxes)
            assert v.overlaps(R(old)), (x, side, old, v)
            if side == "N" and what == "magnetization" and x == "0":
                assert v.overlaps(1-(R(1)/4).gamma()**4/(8*R.pi()**3))
            boxes.append(v)
            row["value"+str(i+1)] = fmt(v)
            row["radius"+str(i+1)] = v.rad().str(12)
        rows.append(row)
    save(out, "comparison", rows)
    print(len(rows), "comparisons", [max(R(row["radius"+str(i)]) for row in rows).str(5)
                                      for i in range(1, 4)])


def mixed(out):
    # Numerical diagnostic in the original x coordinate. No interval
    # certification for the mpmath quadrature is assumed.
    ctx.prec = 540
    rows = []
    for u in ["0.5", "0.125", "0.01", "0.0001"]:
        t = rectangle(R(u), 10)
        for i, j in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (1, 3),
                     (3, 4), (7, 2), (2, 8), (9, 10)]:
            ans = []
            for prec in (45, 70):
                with mp.workdps(prec):
                    e = mp.mpf(u)
                    def fun(x):
                        y = x*x
                        return (mp.sqrt((1+e*y)/(e+y))/(1+y) *
                                (e/(e+y))**i*(e*y/(1+e*y))**j)
                    ans.append(mp.quad(fun, [0, mp.sqrt(e), 1, 1/mp.sqrt(e), mp.inf]))
            with mp.workdps(75):
                b = mp.mpf(t[i][j].mid().str(72, radius=False))
                a, c = ans
                err = max(abs(b-a), abs(b-c), abs(a-c))
                assert err < mp.mpf("1e-38"), (u, i, j, err)
                rows.append(dict(e=u, i=i, j=j, recurrence=fmt(t[i][j]),
                                 direct45=mp.nstr(a, 40), direct70=mp.nstr(c, 55),
                                 abs_diagnostic=mp.nstr(err, 10)))
    save(out, "mixed", rows)
    print(len(rows), "mixed moments", max(float(r["abs_diagnostic"]) for r in rows))


def positive_sums(out):
    # Independent short prefixes and monotonicity bounds on the omitted tail.
    ctx.prec = 340
    rows = []
    stop = 220
    a = [F(0), F(1, 2)]
    for j in range(2, stop+1):
        a.append(a[-1]*2*(j-1)**2/(j*(2*j-1)))
    rest = R.pi()**2/8-rat(sum(a))
    assert rest > 0

    def term(n, t):
        v = F(1)
        for j in range(1, t+1):
            v *= F(2*j-1, 2*(n-j))
        return v

    for k in (6, 14, 32):
        for x, y in [(0, 0), (0, 1), (1, 1), (1, 3), (2, 4), (k-3, k-2), (k-1, k-1)]:
            for h in range(2):
                p, q = gram(k, x, y, h)
                value = rat(p)+R.pi()**2*rat(q)
                def mult(n):
                    return term(n, x)*term(n, y)/(2*(n+1))**h
                partial = rat(sum(a[n]*mult(n) for n in range(k, stop+1)))
                bound = rest*rat(mult(stop+1))
                if x == y == h == 0:
                    assert value.overlaps(partial+bound)
                else:
                    assert partial < value < partial+bound
                rows.append(dict(k=k, x=x, y=y, side=h, value=fmt(value),
                                 partial=fmt(partial), error_limit=fmt(bound)))
    save(out, "sums", rows)
    print(len(rows), "positive tail bounds")


def coefficients(out):
    ctx.prec = 720
    pi2 = R.pi()**2
    coeff = read(out/"coefficients.csv")
    assert len(coeff) >= 13
    for j, row in enumerate(coeff):
        assert j == int(row["power"])
        if j:
            assert F(row["L_squared"]) == 4*F(row["pi_squared"])
    P, M = gamma_constants(ctx.prec)
    rows = []
    for k in [2, 4, 6, 8, 12, 16, 20]:
        e = R(1)/10**k
        L = (4/e).log()
        def term(row):
            a, b, c, d = [rat(F(row[key])) for key in ("L_squared", "L", "one", "pi_squared")]
            return ((a*L+b)*L+c)/pi2+d
        n0 = sum(term(r)*e**i for i, r in enumerate(coeff[:3]))
        n1 = e**3*term(coeff[3])
        n12 = sum(term(r)*e**i for i, r in enumerate(coeff[:13]))
        zn = neel(e, 50, 10, 24)
        z = e/(1+e)
        l = z.sqrt()
        Q = (4/z).log()
        c0 = (1-z)*Q/(2*R.pi())-R(1)/2 + l*(P+M)/pi2-l*z*(M+P/9)/pi2
        c0 += z*z*(Q-1)/(8*R.pi())
        c1 = l*z*z*(P/9+9*M/25)/pi2
        zc = stripe(e, 17)
        for side, true, prev, nxt, more in [("N", zn, n0, n1, n12), ("C", zc, c0, c1, None)]:
            rem = true-prev
            assert abs(rem-nxt) < abs(rem) < abs(rem+nxt)
            if more is not None:
                assert abs(true-more) < abs(rem-nxt)
            rows.append(dict(side=side, e="1e-"+str(k), parent_residual=fmt(rem),
                             predicted_next=fmt(nxt), new_residual=fmt(rem-nxt),
                             reversed_sign=fmt(rem+nxt), ratio=fmt(rem/nxt),
                             through12=fmt(true-more) if more is not None else ""))
    save(out, "next", rows)
    print(len(rows), "sign controls. Ratio at the last e", rows[-2]["ratio"], rows[-1]["ratio"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    folder = Path(sys.argv[2])
    check_values(Path(sys.argv[1]), folder)
    positive_sums(folder)
    coefficients(folder)
    mixed(folder)
