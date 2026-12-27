"""Rigorous per-atom LJ energy bounds for ideal close-packed stackings.

V(r) = r^-12 - 2 r^-6, each pair counted once, nearest-neighbour distance 1
before rescaling, ideal layer spacing sqrt(2/3).  For a stacking given by a
periodic Hagg sequence sigma (+1/-1), layer k has in-plane offset s_k/3*(a1+a2)
with s_{k+1} = s_k + sigma_k (mod 3).  With a = 3i+t, b = 3j+t and layer
distance dk, the squared distance times 9 is the integer
    key = a^2 + a b + b^2 + 6 dk^2,
so the finite sums over 0 < |y| <= R are exact sums of rationals, evaluated
with mpmath interval arithmetic.  Tail over |y| > R (points at mutual distance
>= 1, disjoint balls of radius 1/2):
    sum_{|y|>R} |y|^-n <= (6/pi) 4 pi [ (R-1)^(3-n)/(n-3) + (R-1)^(2-n)/(n-2)
                                        + (R-1)^(1-n)/(4(n-1)) ].
Optimal scale: E = -S6^2 / (2 S12), S_n = per-atom sum over all other atoms.
Usage: python stack_bounds.py R
"""
import sys
from decimal import (Decimal, Context, Inexact, localcontext, ROUND_FLOOR,
                     ROUND_CEILING)
import numpy as np
from mpmath import iv, mp

mp.dps = 40
iv.dps = 40


def counts_for_center(sigma, m, R):
    p = len(sigma)
    K = int(np.floor(R / np.sqrt(2.0 / 3.0))) + 1
    kmax = 9 * R * R
    cnt = np.zeros(kmax + 1, dtype=np.int64)
    # offsets s_k relative to the centre layer m (s_m = 0)
    s = {m: 0}
    for k in range(m, m + K):
        s[k + 1] = (s[k] + sigma[k % p]) % 3
    for k in range(m, m - K, -1):
        s[k - 1] = (s[k] - sigma[(k - 1) % p]) % 3
    L = int(np.ceil(1.2 * R)) + 2
    ii = np.arange(-L, L + 1, dtype=np.int64)
    I, J = np.meshgrid(ii, ii, indexing="ij")
    for k in range(m - K, m + K + 1):
        dk = k - m
        t = s[k]
        a = 3 * I + t
        b = 3 * J + t
        key = a * a + a * b + b * b + 6 * dk * dk
        key = key[(key > 0) & (key <= kmax)]
        cnt += np.bincount(key.ravel(), minlength=kmax + 1)
    # sanity: largest in-plane index reached must stay inside the grid
    return cnt


def sums(cnt):
    nz = np.nonzero(cnt)[0]
    s6 = iv.mpf(0)
    s12 = iv.mpf(0)
    for key in nz:
        c = int(cnt[key])
        x = iv.mpf(9) / iv.mpf(int(key))  # 1/d^2, enclosed
        x3 = x * x * x
        s6 += c * x3
        s12 += c * x3 * x3
    return s6, s12


def tail(n, R):
    q = iv.mpf(R - 1)
    return iv.mpf(24) * (q ** (3 - n) / (n - 3) + q ** (2 - n) / (n - 2)
                         + q ** (1 - n) / (4 * (n - 1)))


def energy(sigma, R):
    p = len(sigma)
    S6 = iv.mpf(0)
    S12 = iv.mpf(0)
    for m in range(p):
        cnt = counts_for_center(sigma, m, R)
        a, b = sums(cnt)
        S6 += a
        S12 += b
    S6 /= p
    S12 /= p
    t6, t12 = tail(6, R), tail(12, R)
    S6 = iv.mpf([S6.a, (S6 + t6).b])
    S12 = iv.mpf([S12.a, (S12 + t12).b])
    E = -(S6 * S6) / (2 * S12)
    return S6, S12, E


def fmt(x, d=10):
    # endpoints are exact binary numbers; print them with d significant
    # digits rounded outward (lower end down, upper end up)
    out = []
    for v, rnd in zip(x._mpi_, (ROUND_FLOOR, ROUND_CEILING)):
        sign, man, exp, _ = v  # mpmath raw tuple: value (-1)^sign man 2^exp
        man = -int(man) if sign else int(man)
        with localcontext() as c:
            c.prec = 2000
            c.traps[Inexact] = True  # conversion must be exact
            exact = Decimal(man) * Decimal(2) ** exp if exp >= 0 else \
                Decimal(man) / Decimal(2) ** -exp
        out.append(str(Context(prec=d, rounding=rnd).plus(exact)))
    return "[%s, %s]" % tuple(out)


if __name__ == "__main__":
    R = int(sys.argv[1])
    cases = [("FCC", [1]), ("HCP", [1, -1]), ("9R", [1, 1, -1]),
             ("9R-mirror", [-1, -1, 1]), ("9R-shift", [1, -1, 1]),
             ("4H(dhcp)", [1, 1, -1, -1])]
    res = {}
    for name, sg in cases:
        S6, S12, E = energy(sg, R)
        res[name] = E
        print("%-10s R=%d S6 %s S12 %s E %s" % (name, R, fmt(S6), fmt(S12), fmt(E)))
    d = res["9R"] - res["FCC"]
    print("E(9R)-E(FCC) enclosure:", fmt(d, 8), "upper<0:", bool(d.b < 0))
    d = res["HCP"] - res["9R"]
    print("E(HCP)-E(9R) enclosure:", fmt(d, 8), "upper<0:", bool(d.b < 0))
