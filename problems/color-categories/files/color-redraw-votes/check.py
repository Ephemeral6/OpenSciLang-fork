"""Direct binomial tails, independent of the increment and prefix implementation."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from math import comb
import csv
import sys

from flint import arb as R, ctx


def save(out, name, rows):
    out.mkdir(exist_ok=True, parents=True)
    with (out/(name+".csv")).open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def rat(t):
    return R(t.numerator)/t.denominator


@lru_cache(None)
def centre(half, bits):
    assert ctx.prec == bits
    return R(comb(2*half+1, half+1))


def tail(p, b, tol):
    """Sum from the smallest majority outwards on the rarer side."""
    if p == Q(1, 2):
        return R(1)/2, 0
    u = rat(min(p, 1-p))
    odds = u/(1-u)
    y = centre(b, ctx.prec)*u**(b+1)*(1-u)**b
    prob = y
    k = 0
    while k < b:
        ratio = (b-k)*odds/(b+2+k)
        rem = y*ratio/(1-ratio)
        assert 0 <= ratio < 1
        if rem < tol:
            prob += R(0).union(rem)
            break
        y *= ratio
        prob += y
        k += 1
    return (1-prob if p > Q(1, 2) else prob), k+1


def exact_control():
    for b in range(11):
        n = 2*b+1
        for j in range(11):
            p = Q(j, 10)
            exact = sum(comb(n, k)*p**k*(1-p)**(n-k) for k in range(b+1, n+1))
            result, _ = tail(p, b, R("1e-45"))
            assert result.overlaps(rat(exact))
    # Keeping m fixed, if every vote redraws the language as well,
    # a majority can never reverse the sign of a one-vote difference.
    for b in (0, 3, 27699, 27700):
        lower, _ = tail(Q(49, 100), b, R("1e-45"))
        higher, _ = tail(Q(51, 100), b, R("1e-45"))
        assert lower < R(1)/2 < higher and (higher+lower).contains(1)


def fmt(v):
    return v.str(33, radius=True)


def run(folder, out):
    ctx.prec = 256
    exact_control()
    source = read(folder/"origin3.csv")
    # Use the exact nominal per-language rates, computed from the source.
    p = {(int(r["id"]), int(r["m"])): Q(int(r["both"]), int(r["splits"]))
         for r in source if int(r["m"]) in (5, 6)}
    who = {int(r["id"]): r["language"] for r in source}
    assert len(p) == 158 and len(who) == 79
    stored = {int(r["votes"]): r for r in read(out/"switch.csv") if r["bits"] == "120"}
    summary, terms, sensitivity = [], [], []
    for votes in (1, 3, 5, 7, 999, 9999, 55397, 55399, 55401):
        b = (votes-1)//2
        last = None
        for bits, tol in ((176, "1e-32"), (256, "1e-50")):
            ctx.prec = bits
            all_rates = {key: tail(q, b, R(tol)) for key, q in p.items()}
            contrasts = {}
            for i in sorted(who):
                a, c = all_rates[i, 5][0], all_rates[i, 6][0]
                contrasts[i] = (c-a)/79
                if bits == 256 and votes in (55399, 55401):
                    terms.append(dict(votes=votes, id=i, language=who[i],
                                      p5=str(p[i, 5]), p6=str(p[i, 6]),
                                      passed5=fmt(a), passed6=fmt(c),
                                      contribution=fmt(contrasts[i])))
            total = sum(contrasts.values())
            other = sum(x for i, x in contrasts.items() if i not in (30, 40))
            first = contrasts[30]
            second = contrasts[40]
            expected = stored[votes]
            lo = R(int(expected["nominal_lo"]))/int(expected["scale"])
            hi = R(int(expected["nominal_hi"]))/int(expected["scale"])
            assert lo < total < hi, (votes, lo, total, hi)
            if last is not None:
                assert all(x.overlaps(y) for x, y in zip(last, (total, first, second, other)))
            last = total, first, second, other
            if votes in (55399, 55401):
                assert first < 0 < second and abs(other) < R("1e-15")
                assert total-first > 0 and total-second < 0
                target = next(r for r in source if (r["id"], r["m"]) == ("40", "5"))
                g, n = int(target["both"]), int(target["splits"])
                assert int(target["near_edge"])+int(target["near_ring"]) == 0
                for offset in [-1, 1]:
                    changed, _ = tail(Q(g+offset, n), b, R(tol))
                    diff = total+(all_rates[40, 5][0]-changed)/79
                    assert diff*offset < 0
                    sensitivity.append(dict(votes=votes, bits=bits, id=40, m=5,
                                            count=g, splits=n, offset=offset,
                                            new_difference=fmt(diff),
                                            drop30=fmt((total-first)*79/78),
                                            drop40=fmt((total-second)*79/78)))
            summary.append(dict(votes=votes, bits=bits, tolerance=tol,
                                total=fmt(total), colorado=fmt(first), guambiano=fmt(second),
                                rest=fmt(other), max_terms=max(k for a, k in all_rates.values())))
            print(votes, bits, total.str(13), other.str(8))
    save(out, "direct", summary)
    save(out, "influence", terms)
    save(out, "sensitivity", sensitivity)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
