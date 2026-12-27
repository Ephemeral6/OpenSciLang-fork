"""Own exact check of the Cohn-Elkies-Kumar type certificate for V(r) = r^-12 - 2 r^-6 (L43).

W(k) = e^{-k} k^2 p(k), p(k) = sum a_n k^n.
H(r)/(4 pi) = int_0^inf k^2 W(k) sin(kr)/(kr) dk = sum_n a_n int_0^inf k^{n+3} e^{-k} sin(kr) dk / r.
With int_0^inf k^m e^{-k} sin(rk) dk = m! Im[(1 - i r)^{-(m+1)}] = m! Im[(1+ir)^{m+1}] / (1+r^2)^{m+1}, m = n+3:
H(r)/(4 pi) = sum_n a_n (n+3)! Im[(1+ir)^{n+4}] / (r (1+r^2)^{n+4}),  H(0)/(4 pi) = sum_n a_n (n+4)!.
"""
import json
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp


def load(path):
    d = json.load(open(path, encoding="utf-8"))
    return Fr(d["s"]), [Fr(x) for x in d["p"]]


# ---------- integer polynomial helpers (coeff lists, index = power) ----------
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def ppow(a, n):
    out = [1]
    for _ in range(n):
        out = pmul(out, a)
    return out


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a = a[:-1]
    return a


def im_over_r(m):
    """Im[(1+ir)^m]/r as a polynomial in Y=r^2, via integer complex recurrence (re, im) * (1 + i r)."""
    # represent (1+ir)^m = A(r) + i B(r) with polynomials in r
    A, B = [1], [0]
    for _ in range(m):
        # (A + iB)(1 + i r) = (A - r B) + i (B + r A)
        rA = [0] + A
        rB = [0] + B
        A, B = padd(A, [-x for x in rB]), padd(B, rA)
    B = trim(B)
    # B is odd in r: B = r * Q(r^2)
    assert all(B[k] == 0 for k in range(0, len(B), 2))
    return [B[k] for k in range(1, len(B), 2)]


def g_poly(s, p):
    """G(Y) = Y^6 (1+Y)^T [V(s r) - H(r)/(4pi)], T = len(p)+3 = highest power of (1+Y) needed; exact Fractions."""
    T = len(p) + 3  # m+1 with m = n+3, n max = len(p)-1
    one_y = [1, 1]
    Vpart = pmul([s ** -12, 0, 0, -2 * s ** -6], ppow(one_y, T))
    Hpart = [0]
    for n, a in enumerate(p):
        m = n + 3
        term = pmul(im_over_r(m + 1), ppow(one_y, T - (m + 1)))
        Hpart = padd(Hpart, [a * math.factorial(m) * x for x in term])
    Hpart = [0] * 6 + Hpart
    return trim(padd(Vpart, [-x for x in Hpart]))


def to_int(a):
    den = math.lcm(*(Fr(x).denominator for x in a))
    return [int(Fr(x) * den) for x in a]


# ---------- method 1: Descartes rule of signs with bisection, exact integers ----------
def variations(a):
    s = [x for x in a if x != 0]
    return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))


def taylor_shift1(a):
    """a(x+1) via synthetic division (integers)."""
    a = list(a)
    n = len(a)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            a[j] += a[j + 1]
    return a


def roots_01(a, depth=0):
    """Number of real roots of integer poly a in (0,1) (exact, via Descartes bisection); returns count, nodes."""
    # roots in (0,1) <-> roots of (1+x)^n a(1/(1+x)) in (0,inf)
    rev = list(reversed(a))
    v = variations(taylor_shift1(rev))
    if v == 0:
        return 0, 1
    if v == 1:
        return 1, 1
    if depth > 60:
        raise RuntimeError("not decided")
    n = len(a) - 1
    # left half: b(x) = 2^n a(x/2); right half: b(x+1)
    b = [a[k] * 2 ** (n - k) for k in range(n + 1)]
    c1, n1 = roots_01(b, depth + 1)
    mid = 1 if sum(b) == 0 else 0  # root exactly at x = 1/2
    c2, n2 = roots_01(taylor_shift1(b), depth + 1)
    return c1 + c2 + mid, n1 + n2 + 1


def positive_roots(a):
    """Exact number of distinct-or-multiple real roots of a in (0,inf) (counted with Descartes 0/1 isolation)."""
    a = trim(to_int(a))
    while a[0] == 0:
        a = a[1:]
    # roots in (0,1)
    c1, n1 = roots_01(a)
    # roots in (1,inf): x = 1/y with y in (0,1)  -> reversed polynomial
    c2, n2 = roots_01(list(reversed(a)))
    at1 = 1 if sum(a) == 0 else 0
    return c1 + c2 + at1, n1 + n2


# ---------- method 2: python-flint certified complex roots ----------
def flint_positive_roots(a):
    import flint
    a = trim(to_int(a))
    P = flint.fmpz_poly(a)
    pos, undecided, total = 0, 0, 0
    for root, mult in P.complex_roots():
        total += mult
        if not root.imag.contains(0):
            continue  # certainly non-real
        if root.real < 0:
            continue
        if root.real > 0 and root.imag == 0:
            pos += mult
        else:
            undecided += mult
    return pos, undecided, total


def bound_exact(p):
    return -Fr(1, 2) * sum(a * math.factorial(n + 4) for n, a in enumerate(p))


def peval(a, x):
    out = 0
    for c in reversed(a):
        out = out * x + c
    return out


def check(s, p, label, verbose=True):
    G = g_poly(s, p)
    rA, nA = positive_roots(p)
    rB, nB = positive_roots(G)
    fA = flint_positive_roots(p)
    fB = flint_positive_roots(G)
    okA = rA == 0 and p[0] > 0
    okB = rB == 0 and G[0] > 0
    b = bound_exact(p)
    if verbose:
        print(f"[{label}] deg p={len(p)-1}, deg G={len(G)-1}, p(0)={float(p[0]):.6g}, G(0)={float(G[0]):.6g}, lead G={float(G[-1]):.6g}")
        print(f"   Descartes: roots of p in (0,inf)={rA} ({nA} nodes), of G={rB} ({nB} nodes)")
        print(f"   flint arb: p (pos,undecided,deg)={fA}, G={fB}")
        print(f"   (A) {'holds' if okA else 'FAILS'}  (B) {'holds' if okB else 'FAILS'}  bound={float(b):.12f}")
    return okA, okB, b, G


if __name__ == "__main__":
    s, p = load(sys.argv[1])
    print("== positive control for the root counters")
    for poly, name in [([6, -5, 1], "(Y-2)(Y-3)"), ([4 + Fr(1, 10 ** 9), -4, 1], "(Y-2)^2+1e-9"), ([4, -4, 1], "(Y-2)^2")]:
        try:
            dc = positive_roots(poly)[0]
        except RuntimeError:
            dc = "undecided (multiple root)"
        print(f"   {name}: Descartes {dc}, flint (pos,undecided,deg) {flint_positive_roots(poly)}")
    print("== closed form vs mpmath quadrature of H/(4pi)")
    mp.mp.dps = 40
    G = g_poly(s, p)
    def H_closed(r):
        r = mp.mpf(r)
        return sum(mp.mpf(a.numerator) / a.denominator * math.factorial(n + 3) * mp.im((1 + 1j * r) ** (n + 4)) / (r * (1 + r * r) ** (n + 4)) for n, a in enumerate(p))
    def H_quad(r):
        r = mp.mpf(r)
        f = lambda k: mp.exp(-k) * k ** 4 * sum(mp.mpf(a.numerator) / a.denominator * k ** n for n, a in enumerate(p)) * mp.sin(k * r) / (k * r)
        return mp.quad(f, mp.linspace(0, 120, 61))
    for r in ("0.5", "1.0", "2.8675", "5.0"):
        hc, hq = H_closed(r), H_quad(r)
        Y = mp.mpf(r) ** 2
        Gv = peval([mp.mpf(c.numerator) / c.denominator for c in G], Y)
        Vs = (mp.mpf(r) * mp.mpf(11) / 10) ** -12 - 2 * (mp.mpf(r) * mp.mpf(11) / 10) ** -6
        print(f"   r={r}: closed={mp.nstr(hc, 18)} quad={mp.nstr(hq, 18)} |diff|={mp.nstr(abs(hc-hq), 3)}; G/(Y^6(1+Y)^T) - (V(1.1r)-H) = {mp.nstr(Gv / (Y ** 6 * (1 + Y) ** (len(p) + 3)) - (Vs - hc), 3)}")

    print("== the certificate")
    okA, okB, b, G = check(s, p, "certificate")
    print("   exact bound =", b)
    target = Fr(-4588633554908706219926269761027, 5 * 10 ** 29)
    print("   equals 87d0's fraction:", b == target, "; decimal:", mp.nstr(mp.mpf(b.numerator) / b.denominator, 25))

    print("== grid margins (floating point, information only)")
    mp.mp.dps = 30
    pf = [float(a) for a in p]
    best = min((sum(c * (k / 100) ** n for n, c in enumerate(pf)), k / 100) for k in range(0, 8001))
    print(f"   min p(k), k in [0,80] step 0.01: {best[0]:.8g} at k={best[1]}")
    Gm = [mp.mpf(c.numerator) / c.denominator for c in G]
    T = len(p) + 3
    worst = (mp.inf, None)
    for i in range(1, 4001):
        r = mp.mpf(i) / 400
        Y = r * r
        Vs = (r * mp.mpf(11) / 10) ** -12 - 2 * (r * mp.mpf(11) / 10) ** -6
        rel = peval(Gm, Y) / (Y ** 6 * (1 + Y) ** T) / abs(Vs)
        if rel < worst[0]:
            worst = (rel, r)
    print(f"   min (V(1.1r)-H/4pi)/|V(1.1r)|, r in (0,10] step 0.0025: {mp.nstr(worst[0], 6)} at r={mp.nstr(worst[1], 6)}")

    print("== changed certificates (negative controls)")
    for label, s2, p2 in [("s=1.11", Fr(111, 100), p), ("s=1.09", Fr(109, 100), p), ("p*0.99", s, [a * Fr(99, 100) for a in p]),
                          ("a0-1e-4", s, [p[0] - Fr(1, 10 ** 4)] + p[1:]), ("a22/2", s, p[:-1] + [p[-1] / 2]), ("p*1.01", s, [a * Fr(101, 100) for a in p])]:
        okA, okB, b, _ = check(s2, p2, label, verbose=False)
        print(f"   {label}: (A) {'holds' if okA else 'FAILS'}, (B) {'holds' if okB else 'FAILS'}, bound if valid = {float(b):.4f}")
