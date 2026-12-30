"""Exact log-power coefficients obtained by truncating the finite-e proof."""
from fractions import Fraction as F
from pathlib import Path
from math import comb
import csv
import sys
from sympy import QQ
from sympy.polys.rings import ring
from moments import d, gram

A, x, L, P = ring("e,L,P", QQ)  # P is pi squared in this file


def truncate(poly, n):
    return A.from_dict({power: v for power, v in poly.items() if power[0] <= n})


def elliptic(n):
    # DLMF 19.12.1--3, complementary modulus e.
    K, E, shift = L, A.one, F(0)
    for j in range(1, n//2+1):
        shift += F(1, (2*j-1)*j)
        w = d(j)**2*x**(2*j)
        K += w*(L-shift)
        E += F(2*j, 2*j-1)*w*(L-shift+F(1, 2*j*(2*j-1)))
    return K, E


def finite(n, k):
    cut = lambda y: truncate(y, n)
    K, E = elliptic(n)
    even = sum((x**j for j in range(0, n+1, 2)), A.zero)
    allpowers = sum((x**j for j in range(n+1)), A.zero)
    v = [K, cut((E-x**2*K)*even)]
    for j in range(1, k):
        v.append(cut((2*j*(1-2*x**2)*v[j]+(2*j-1)*x**2*v[j-1])*even/(2*j+1)))
    right = [cut((1+x)*K/2)]
    for j in range(k):
        right.append(cut(x*allpowers*(v[j]-right[j])))
    ans = A.zero
    for i in range(k):
        if i == 0:
            row = right
        else:
            prev = row
            row = [cut((1+x)*v[i]-right[i])]
            for j in range(1, k+1):
                row.append(cut(x**2*even*(prev[j-1]-row[j-1]-prev[j])))
        ans += d(i)*cut(row[0]**2-sum(d(j)*row[j]**2/(2*j-1) for j in range(1, k+1)))
    return ans


def tail(n, k, q, side):
    out = A.zero
    for p in range(q):
        degree = n-4*p-2*side
        if degree < 0:
            continue
        c = []
        half = F(1)
        h, s = A.one, A.one
        for j in range(degree+1):
            if j:
                half *= F(2*p+2*j-1, 2*j)
                h = half*x**(2*j)
                s = truncate(h+x*s, degree)
            c.append(s if side else truncate(x*h+(1-x)*s, degree))
        part = A.zero
        for r in range(degree+1):
            for j in range(r+1):
                u, v = gram(k, p+j, p+r-j, side)
                part += (-1)**r*(u+P*v)*truncate(c[j]*c[r-j], degree)
        # For side 1 the outer subtraction is included here.
        factor = -d(p) if side else -d(p)/(2*p-1)
        out += factor*x**(4*p+2*side)*part
    return out


def coefficients(n, extra=0):
    q = n//4+1
    k = n+1+q+extra
    result = 2*(finite(n, k)+tail(n, k, q, 0)+tail(n, k, q, 1))-P/2
    assert all(power[0] <= n and power[1:] in ((2, 0), (1, 0), (0, 0), (0, 1))
               for power in result)
    return [tuple(str(result.get((i, *key), 0)) for key in
                  [(2, 0), (1, 0), (0, 0), (0, 1)]) for i in range(n+1)]


def run(out, n):
    out.mkdir(exist_ok=True, parents=True)
    data = coefficients(n)
    assert data == coefficients(n, 3)
    assert data[:3] == [("1/2", "0", "0", "-1/4"), ("1", "-1", "-1", "1/4"),
                        ("3/4", "-7/4", "-1/2", "3/16")]
    with (out/"coefficients.csv").open("w", newline="", encoding="utf8") as f:
        rows = csv.writer(f, lineterminator="\n")
        rows.writerow(["power", "L_squared", "L", "one", "pi_squared"])
        for i, v in enumerate(data):
            print(i, *v)
            rows.writerow([i, *v])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]), int(sys.argv[2]))
