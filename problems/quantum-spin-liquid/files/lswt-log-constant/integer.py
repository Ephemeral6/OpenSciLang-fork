"""Integer implementation of the two constant-term formulas; no elliptic library."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from pathlib import Path
import csv
import sys


@lru_cache(None)
def half(t, n):
    """4**n times binom(t/2,n) for signed integer t."""
    if n == 0:
        return 1
    a, r = divmod(half(t, n-1)*2*(t-2*n+2), n)
    assert r == 0
    return a


def edge(i, j, limit, reverse):
    """Coefficient n is 4**(n-i-j) times [e**n] X_ij or Y_ij."""
    result = [0]*(limit+1)
    start, offset, base, top = (1+2*i, j-1, i, -1-2*i) if reverse else (2*j, i, j, 1-2*j)
    for a in range((limit-start)//2+1):
        first = half(top, a)
        for b in range(max(0, offset-base-a), limit-start-2*a+1):
            n = start+2*a+b
            k = base+a+b
            m = k-offset
            value = first*half(2*k-1, m)
            result[n] += -value if (b+m) % 2 else value
    return result


def calculate(nmax):
    aa, dd = [0]*(nmax+1), [0]*(nmax+1)
    examples, compared = [], 0
    for r in range(nmax//2+1):
        for i in range(r+1):
            j = r-i
            last = nmax-r
            x, y = (edge(i, j, last, rev) for rev in [False, True])
            assert all(t == 0 for t in x[:r]+y[:r])
            for n in range(r, last+1):
                expected = ((-1)**r*comb(n-1, r-1)*4**(n-r) if r else int(n == 0))
                assert x[n]-y[n] == expected
                compared += 1
                if i <= 3 and j <= 3 and n <= 10:
                    examples.append(dict(i=i, j=j, order=n, scaled_X=x[n], scaled_Y=y[n],
                                         scaled_difference=expected))
            # Weights are 4**(2*r) times d_i beta_j.
            weight = 4**r*comb(2*i, i)*(-1)**j*half(1, j)
            for a in range(r, nmax//2+1):
                for b in range(a, nmax-a+1):
                    factor = weight*(1 if a == b else 2)
                    aa[a+b] += factor*(x[a]+y[a])*(x[b]+y[b])
                    dd[a+b] += factor*(x[a]*x[b]+y[a]*y[b])
    assert aa[0] == dd[0] == 1
    print("contour comparisons", compared)
    return aa, dd, examples


def save(out, key, rows):
    out.mkdir(exist_ok=True, parents=True)
    with (out/(key+".csv")).open("w", newline="", encoding="utf8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def main(prior, out, nmax):
    assert nmax >= 64
    with (prior/"coefficients.csv").open(encoding="utf8") as f:
        known = {int(t["power"]): t for t in csv.DictReader(f)}
    assert set(known) == set(range(65))
    aa, dd, examples = calculate(nmax)
    save(out, "moments", examples)
    result = []
    odds = []
    for n, (a, d) in enumerate(zip(aa, dd)):
        A = Q(a, 2*4**n)
        D = Q(d, 4*4**n)-Q(n == 0, 2)
        assert 2*d-a == int(n == 0)
        if n:
            z = 4**(n-1)*A
            assert z.denominator == 1
            parity = z.numerator % 2
            assert parity == int(n & (n-1) == 0)
            assert A == 4*D
            if parity:
                odds.append(n)
        else:
            z = parity = ""
            assert A == Q(1, 2) and D == -Q(1, 4) and A != 4*D
        if n in known:
            assert A == Q(known[n]["L_squared"]) and D == Q(known[n]["pi_squared"])
        result.append(dict(order=n, A=str(A), D=str(D), scaled=z, odd=parity,
                           compared=int(n in known)))
    save(out, "coefficients", result)
    print("known rows", len(known), "through", nmax, "odd at", odds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))
