"""Reconstruct relative cell radii from the Pirozzoli stretching law.
The grid law and rounding convention are model assumptions, not archive facts.
"""
from decimal import Decimal as D, ROUND_HALF_EVEN, localcontext
from fractions import Fraction as F
from pathlib import Path
import sys

from profiles import ORDER, RE, data, read, write
from source import BUDGET, PROFILES

PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862")


def radii(n, legacy=False, precision=55):
    with localcontext() as ctx:
        ctx.prec = precision
        c = D(".75") if legacy else PI*D(".4")
        b = D(16 if legacy else 40)
        def f(i):
            j = D(i)
            h = (j/b)**2
            return (D(".05")*j+(j*c)**(D(4)/3)*h)/(1+h)
        z = [f(j) for j in range(n+1)]
        return [1-(l+r)/(2*z[-1]) for l, r in zip(z, z[1:])]


def round_sig(x, digits):
    if not digits:
        return x
    unit = D(1).scaleb(x.adjusted()-digits+1)
    return x.quantize(unit, rounding=ROUND_HALF_EVEN)


def limits(raw, divisor):
    # Include endpoints even at half-way cases. All ratios here are positive.
    x = D(raw)
    half = F(D(1).scaleb(x.as_tuple().exponent))/2
    return (F(x)-half)/divisor, (F(x)+half)/divisor


def interval(tokens, radius, digits, coord="radius"):
    y = [(1-F(round_sig(r, digits)) if coord == "radius" else
          F(round_sig(1-r, digits))) for r in radius]
    assert len(tokens) == len(y)
    pairs = [limits(x, d) for x, d in zip(tokens, y)]
    low, high = zip(*pairs)
    a, b = max(low), min(high)
    return a, b, low.index(a)+1, high.index(b)+1, pairs


def main(raw, out):
    t, _ = read(raw)
    rows, choices = [], []
    for family, listing in [("profile", PROFILES), ("budget", BUDGET)]:
        for name, path in listing.items():
            tokens = [x[0] for x in data(raw/path)]
            n = len(tokens)+(3 if family == "budget" else 1)
            old = name.startswith("2021")
            take = slice(1, -2) if family == "budget" else slice(0, -1)
            rs = radii(n, old)[take]
            alt = radii(n, old, 36)[take]
            assert [round_sig(u, 10) for u in rs] == [round_sig(u, 10) for u in alt]
            a, b, lo, hi, parts = interval(tokens, rs, 10)
            mid = (a+b)/2
            ref = t[name][1] if name in ORDER else None
            rows.append(dict(family=family, case=name, cells=n, rows=len(tokens),
                             Re_doc_profile=RE[name], Re_global=ref, inferred=float(mid),
                             min_Re=float(a), max_Re=float(b), possible=int(a <= b),
                             low_row=lo, high_row=hi, exact_min=str(a), exact_max=str(b),
                             global_in=int(a <= ref <= b) if ref else "",
                             incompatible_rows=sum(not l <= ref <= h for l, h in parts) if ref else ""))
            for d, coord in [(i, "radius") for i in (0, 8, 9, 10, 11, 12)]+[(10, "distance")]:
                L, U, _, _, _ = interval(tokens, rs, d, coord)
                choices.append(dict(family=family, case=name, rounded=coord,
                                    digits=d, lower=float(L), upper=float(U),
                                    gap=float(L-U), compatible=int(L <= U)))
            print(family, name, "%.10f" % float(mid), float(b-a), rows[-1]["incompatible_rows"])
    write(out/"scale.csv", rows)
    write(out/"rounding.csv", choices)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
