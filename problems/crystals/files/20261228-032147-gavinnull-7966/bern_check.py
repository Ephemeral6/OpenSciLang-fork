"""Independent check of the LP certificate lower-bound-9.1773.json.

Conditions (W(k) = e^-k k^2 p(k), H(r) = 4*pi * int k^2 W(k) sin(kr)/(kr) dk):
  (A) p(k) >= 0 for k >= 0
  (B) H(r)/(4 pi) <= V(s r) for r > 0, V(r) = r^-12 - 2 r^-6
Bound: sum_{i<j} V >= -(N/2) * sum a_n (n+4)!.
Positivity is decided exactly with Bernstein coefficients on [0,1] and
de Casteljau subdivision (rational arithmetic); [1,inf) via the reversed
polynomial. Usage: python bern_check.py CERT.json
"""
import json, sys
from fractions import Fraction as F
from math import comb, factorial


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


def ppow(a, e):
    out = [1]
    for _ in range(e):
        out = pmul(out, a)
    return out


def peval(c, x):
    v = 0
    for a in reversed(c):
        v = v * x + a
    return v


def trim(c):
    c = list(c)
    while c and c[-1] == 0:
        c.pop()
    return c


def bernstein(c):
    n = len(c) - 1
    return [sum(F(comb(k, i), comb(n, i)) * c[i] for i in range(k + 1)) for k in range(n + 1)]


def split(b):
    """de Casteljau at 1/2: Bernstein coeffs on left and right halves."""
    left, right, cur = [], [], list(b)
    while cur:
        left.append(cur[0])
        right.append(cur[-1])
        cur = [(cur[i] + cur[i + 1]) / 2 for i in range(len(cur) - 1)]
    return left, right[::-1]


def positive_on_unit(c, depth_max=60):
    """True if c(x) > 0 on [0,1] proved; returns (ok, boxes, witness)."""
    stack, boxes = [(bernstein(c), F(0), F(1), 0)], 0
    while stack:
        b, lo, hi, d = stack.pop()
        boxes += 1
        if min(b) > 0:
            continue
        if b[0] <= 0:
            return False, boxes, lo
        if b[-1] <= 0:
            return False, boxes, hi
        if d >= depth_max:
            return False, boxes, (lo + hi) / 2
        l, r = split(b)
        mid = (lo + hi) / 2
        stack.append((l, lo, mid, d + 1))
        stack.append((r, mid, hi, d + 1))
    return True, boxes, None


def positive_on_halfline(c):
    """c(x) > 0 on [0, inf): [0,1] directly, [1,inf) via u^n c(1/u) on (0,1]."""
    c = trim(c)
    ok1, b1, w1 = positive_on_unit(c)
    ok2, b2, w2 = positive_on_unit(c[::-1])
    w = w1 if w1 is not None else (1 / w2 if w2 else None)
    return ok1 and ok2, b1 + b2, w


def Qpoly(m):
    """Im[(1+ir)^m]/r as polynomial in Y = r^2."""
    return [comb(m, 2 * t + 1) * (-1) ** t for t in range((m - 1) // 2 + 1)]


def build(a, s):
    n_max = len(a) - 1
    M = n_max + 4  # largest power of (1+Y) in denominators
    one_y = [1, 1]
    # G = Y^6 (1+Y)^M [V(s r) - H/(4pi)]
    G = pmul(ppow(one_y, M), [s ** -12, 0, 0, -2 * s ** -6])
    for n, an in enumerate(a):
        term = pmul(Qpoly(n + 4), ppow(one_y, M - (n + 4)))
        term = [-an * factorial(n + 3) * x for x in term]
        G = padd(G, [0] * 6 + term)
    return trim(G)


def check(a, s, label):
    okA, bA, wA = positive_on_halfline(a)
    G = build(a, s)
    okB, bB, wB = positive_on_halfline(G)
    bound = -F(1, 2) * sum(an * factorial(n + 4) for n, an in enumerate(a))
    wit = ""
    if not okA and wA is not None:
        wit += f"  p({float(wA):.6g})={float(peval(a, wA)):.3e}"
    if not okB and wB is not None:
        wit += f"  G at r={float(wB) ** 0.5:.6g}: {float(peval(G, wB)):.3e}"
    print(f"{label}: (A) {okA} [{bA} boxes]  (B) {okB} [{bB} boxes]  deg G={len(G)-1}"
          f"  bound={float(bound):.10f}{wit}")
    return okA, okB, bound, G


def main():
    d = json.load(open(sys.argv[1]))
    s = F(d["s"])
    a = [F(x) for x in d["p"]]
    okA, okB, bound, G = check(a, s, "certificate")
    print("p(0) =", float(a[0]), " G(0) =", float(G[0]), " lead(G) =", float(G[-1]))
    print("exact bound =", bound)
    # 30 decimal digits of |bound|
    num = -bound
    q, r = divmod(num.numerator * 10 ** 30, num.denominator)
    print("|bound| = %d.%030d..." % divmod(q, 10 ** 30))
    print("bound >= -9.177267109818:", bound >= F(-9177267109818, 10 ** 12))
    print("bound >= -9.1773:", bound >= F(-91773, 10 ** 4))
    # closed form vs direct rational evaluation via complex arithmetic at sample points
    for r in [F(1, 2), F(1), F(28675, 10000), F(5)]:
        Y = r * r
        z = (1, r)  # 1 + i r as pair
        Hc = F(0)
        for n, an in enumerate(a):
            m = n + 4
            re, im = F(1), F(0)
            for _ in range(m):
                re, im = re - im * r, im + re * r
            Hc += an * factorial(n + 3) * im / (r * (1 + Y) ** m)
        V = (s * r) ** -12 - 2 * (s * r) ** -6
        lhs = V - Hc
        rhs = peval(G, Y) / (Y ** 6 * (1 + Y) ** (len(a) + 3))
        print(f"r={float(r)}: H/4pi={float(Hc):.15g}  V(sr)-H/4pi={float(lhs):.6e}  G-form equal: {lhs == rhs}")
    # numeric integral check (mpmath) of H/(4pi)
    try:
        import mpmath as mp
        mp.mp.dps = 30
        af = [mp.mpf(x.numerator) / x.denominator for x in a]
        for r in [0.5, 2.8675]:
            f = lambda k: mp.e ** (-k) * k ** 4 * sum(c * k ** i for i, c in enumerate(af)) * mp.sin(k * r) / (k * r)
            val = mp.quad(f, mp.linspace(0, 200, 41))
            print(f"quad r={r}: {mp.nstr(val, 18)}")
    except ImportError:
        pass
    # negative / positive controls
    print("controls:")
    check(a, F(111, 100), "s=1.11")
    check(a, F(109, 100), "s=1.09")
    check([x * F(99, 100) for x in a], s, "p*0.99")
    check([x * F(101, 100) for x in a], s, "p*1.01")
    check([a[0] - F(1, 10 ** 4)] + a[1:], s, "a0-1e-4")
    check(a[:-1] + [a[-1] / 2], s, "a22/2")


if __name__ == "__main__":
    main()
