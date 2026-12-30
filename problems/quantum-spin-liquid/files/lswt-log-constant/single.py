"""A one-sum integer check, with the unsummed coefficient retained as a control."""
from fractions import Fraction as Q
from math import comb, pi, sqrt
import csv
from pathlib import Path
import sys


def rows(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def exponent(v):
    if v <= 0:
        raise ArithmeticError("positive coefficients only")
    return (v & -v).bit_length()-1


def run(out, stop):
    prior = {int(r["order"]):r for r in rows(out/"coefficients.csv")}
    assert stop >= max(prior)
    choose = [comb(2*k, k) for k in range(stop+1)]
    beta = [1]+[-choose[k]//(2*k-1) for k in range(1, stop+1)]
    assert all(beta[k]*(1-2*k) == choose[k] for k in range(stop+1))
    data = []
    for n in range(1, stop+1):
        # Adjacent binomial difference, not a floating-point probability.
        z = 0
        left, previous = 1, 0
        for k in range((n+1)//2):
            weight = left-previous
            assert weight > 0
            z += weight*choose[k]*choose[n-k]
            if k == 0:
                boundary = z
            previous, left = left, left*(n-1-k)//(k+1)
        assert (z-boundary) % 4 == 0
        z, rem = divmod(z, 2)
        assert not rem
        A = Q(z, 4**(n-1))
        if n in prior:
            assert A == Q(prior[n]["A"]) == 4*Q(prior[n]["D"])
            # Test the two coefficient ranges before collapsing the sums.
            mass = 2**n
            value = 0
            for a in range(n//2+1):
                b = n-a
                inside = max(0, mass-2*comb(n, a))
                value += beta[a]*choose[b]*mass + choose[a]*beta[b]*inside
                mass = inside
            assert value == 4*z
        val = exponent(z)
        assert (val == 0) == (n.bit_count() == 1)
        guess = 3*(n.bit_count()-1)+max(0, exponent(n+1)-1)
        norm = float(A/2**n)*n**1.5
        data.append(dict(order=n, compared=int(n in prior), scaled=z,
                         valuation=val, proposed_valuation=guess,
                         agrees=int(val == guess), normalized=format(norm, ".14g")))
    with (out/"single.csv").open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    disagree = [r["order"] for r in data if not r["agrees"]]
    print("last", stop, "odd", [r["order"] for r in data if r["valuation"] == 0])
    print("stronger conjecture mismatches", len(disagree), disagree[:8])
    print("normalized", data[-1]["normalized"], "limit", 2*sqrt(2)/pi**1.5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]), int(sys.argv[2]))
