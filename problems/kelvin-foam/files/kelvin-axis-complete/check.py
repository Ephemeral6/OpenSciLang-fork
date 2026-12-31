"""Checks for kelvin-axis-complete. Python 3.9+, SymPy and NumPy.
Use --exact-only to skip the NumPy scan. No downloads or data files.
"""
from fractions import Fraction as Q
from math import isqrt
from sys import argv


def identities():
    import sympy as sp
    x, y, z, a, w, d, u = sp.symbols("x y z a w d u")
    S = x*x+y*y+z*z
    P = (x*y)**2+(y*z)**2+(z*x)**2
    T = (x*y*z)**2
    prod = sp.prod(a+(x+i*y+j*z)**2 for i in (-1, 1) for j in (-1, 1))
    assert sp.expand(prod-((a+S)**2-4*P)**2-64*a*T) == 0
    p = (1+2*w-3*w*w)/4
    q = w*(1-w)**2/4

    def dp(expr):
        return sp.cancel(expr.diff(w)/p.diff(w))

    assert sp.cancel(dp(q)-(1-w)/2) == 0
    assert sp.cancel(dp(dp(q))+1/(1-3*w)) == 0
    B = (a+2-w)**2-8*w*(1-w)
    D = ((a+1)**2-4*p)**2+64*a*q
    assert sp.expand(D-(a+w)**2*B) == 0
    assert sp.cancel(dp(D)+8*(a+w)*(a+3*w-2)) == 0
    assert sp.cancel(dp(dp(D))-32+64*a/(1-3*w)) == 0
    k = a+3*w
    N = 2*(1-3*w)*(k-2)**2+(k-1)*B
    assert sp.cancel((dp(D)**2-D*dp(dp(D)))*(1-3*w)
                     -32*(a+w)**2*(N+a*B)) == 0
    n = sp.expand(N.subs({a: u-d, w: (1-u)/3}))
    assert n.diff(u, 2) == -16*d/3
    assert sp.expand(n.subs(u, d)-d*(1+d)**2) == 0
    assert sp.expand(n.subs(u, 1)-(2-5*d+8*d*d-d**3)) == 0
    root = sp.sqrt(3)
    knots = list(map(sp.Rational, [0, Q(1, 9), Q(1, 3), Q(1, 2), Q(2, 3), 1]))
    weights = [4+12*root, -18*root, -12, 8, 12*root, -6*root]
    assert sum(weights) == sum(t*c for t, c in zip(knots, weights)) == 0
    kernel = [sp.expand(sum(c*max(0, t-b) for b, c in zip(knots, weights)))
              for t in knots]
    assert kernel == [0, (4+12*root)/9, sp.Rational(4, 3), -root, -2*root, 0]
    print("Exact polynomial and kernel identities passed.")


def sign(r):
    # Bound D = H(e) - H(h) using rational intervals on every radical.
    # Multiplying the radicand by 3 absorbs sqrt(3) on diagonal terms.
    lo = hi = Q(0)
    scale = 10**60
    for coeff, factor, t in [(4, 1, 0), (8, 1, Q(1, 2)),
                             (12, 3, 0), (12, 3, Q(2, 3)),
                             (-12, 1, Q(1, 3)), (-6, 3, 1), (-18, 3, Q(1, 9))]:
        q = factor*(r*r+(1-r*r)*t)
        k = isqrt(q.numerator*scale**2//q.denominator)
        bounds = [coeff*Q(j, scale) for j in (k, k+1)]
        lo += min(bounds)
        hi += max(bounds)
    assert hi < 0 or lo > 0
    return -1 if hi < 0 else 1


def bracket():
    base = 10**24
    left, right = base//2, 3*base//4
    assert sign(Q(left, base)) == -1 and sign(Q(right, base)) == 1
    while right-left > 1:
        mid = (left+right)//2
        if sign(Q(mid, base)) < 0:
            left = mid
        else:
            right = mid
    print("Strict bracket", f"0.{left:024d}", f"0.{right:024d}")
    return float(Q(left, base))


def scan(center):
    import numpy as np
    m = 1024
    j, k = np.tril_indices(m+1)
    x = m/np.sqrt(m*m+j*j+k*k)
    y, z = x*j/m, x*k/m
    projections = [v*v for v in (x, y, z)]
    diag = [v*v/3 for v in (x+y+z, x+y-z, x-y+z, x-y-z)]
    e, h = len(j)-1-m, len(j)-1
    assert (j[e], k[e], j[h], k[h]) == (m, 0, m, m)
    ratios = list(np.linspace(0.125, 0.97, 35))
    ratios += [center+i*1e-5 for i in range(-20, 21)]
    gaps = []
    for r in ratios:
        def total(group):
            return sum(np.sqrt(r*r+(1-r*r)*q) for q in group)
        values = 4*total(projections)+6*np.sqrt(3)*total(diag)
        expected = min(values[e], values[h])
        # Removing both proposed optimizers must strictly raise the minimum.
        values[[e, h]] = np.inf
        gaps.append((float(values.min()-expected), float(r)))
    print("Directions, ratios, smallest sampled excess in H and its r",
          len(k), len(ratios), min(gaps))
    assert min(gaps)[0] > 1e-12


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    identities()
    center = bracket()
    if "--exact-only" not in argv:
        scan(center)
