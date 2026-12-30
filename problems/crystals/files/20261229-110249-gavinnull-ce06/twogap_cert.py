# Independent Arb (ball arithmetic) recomputation of the constants of the
# "Two-gap comparison" in X. Bai, PROOF.md (physics-commons-solutions,
# commit f1cbecf, pc-90740).  Written from the formulas re-derived in the
# record; it does not use the author's verify.py.
#
# For every slab j=0..5 it prints rigorous enclosures of
#   K, mu, a1, a2, T, the cost sums, and the two final coefficients
#   cS = T - (even n>=4 horizontal) - (odd n>=3 horizontal)
#   cD = 2K(Z/Y)^6 - (odd n>=3 vertical)
# The lemma needs cS > 0 and cD > 0; the paper states cS > 4/100, cD > 69/100.
#
# usage: python3 twogap_cert.py [cells [a0 bmax L U nslabs]]
#   defaults 256 0.855 1.032 0.62 0.90 6 (the values of the paper); other
#   values only explore how far the same estimates reach (negative controls).
import sys, math
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 160
CELLS = int(sys.argv[1]) if len(sys.argv) > 1 else 256
PI = arb.pi()
ARGS = sys.argv[2:7] if len(sys.argv) > 6 else ["0.855", "1.032", "0.62", "0.90", "6"]
A0 = arb(ARGS[0]); BMAX = arb(ARGS[1]); L = arb(ARGS[2]); U = arb(ARGS[3]); NSLAB = int(ARGS[4])
Z = 2 * L; Y = 2 * U
S_ = arb(1) / 40            # the constant s = 1/40
LMAX = 40                   # explicit dual shells, tail bounded below
NMAX = 61                   # explicit layer counts n, tail bounded below


def P(d, x):
    """Taylor majorant of K_d(x)/(sqrt(pi/(2x)) e^{-x})."""
    tot = arb(1); term = arb(1)
    for i in range(1, d + 1):
        term = term * (4 * d * d - (2 * i - 1) ** 2) / (8 * i * x)
        tot += term
    return tot


def W(t, z):
    return PI ** 3 * (t / z) ** 2 / (t * z).sqrt() * (-2 * PI * t * z).exp()


def B(j, t, z):
    x = 2 * PI * t * z
    return W(t, z) * (2 * PI * t) ** j * (PI * t / z) ** 3 * P(5 + j, x) / 120


def M(j, t, z):
    x = 2 * PI * t * z
    return B(j, t, z) + W(t, z) * (2 * PI * t) ** j * P(2 + j, x)


def e_cell(x0, y0):
    return (PI * y0 / Z) ** 3 * P(5, 2 * PI * x0 * Z) / 120 - 1 - 15 / (16 * PI * y0 * Y)


def C(l):
    return arb(16 * l ** 3 + 2 * l) / 3


def upper(a):  # upper endpoint as an arb point (exact enclosure end)
    return arb(a.upper())


def lower(a):
    return arb(a.lower())


def shell_sum(fn, r, z, lmin, pw):
    """sum_{l>=lmin} fn(l) with fn(l) ~ l^pw exp(-2 pi l r z) * (decreasing).
    Explicit to LMAX, geometric tail with ratio ((l+1)/l)^pw exp(-2 pi r z)."""
    tot = arb(0)
    for l in range(lmin, LMAX + 1):
        tot += fn(l)
    q = (arb(LMAX + 1) / LMAX) ** pw * (-2 * PI * r * z).exp()
    assert q < 1
    tot += fn(LMAX + 1) / (1 - q)       # bounds sum_{l>LMAX}
    return tot


def cells_max(fun, lo, hi):
    """max over CELLS equal cells [x0,y0] of fun(x0,y0) (upper bound)."""
    best = None
    for i in range(CELLS):
        x0 = lo + (hi - lo) * i / CELLS
        y0 = lo + (hi - lo) * (i + 1) / CELLS
        v = upper(fun(x0, y0))
        best = v if best is None else (v if v > best else best)
    return best


def cells_min(fun, lo, hi):
    best = None
    for i in range(CELLS):
        x0 = lo + (hi - lo) * i / CELLS
        y0 = lo + (hi - lo) * (i + 1) / CELLS
        v = lower(fun(x0, y0))
        best = v if best is None else (v if v < best else best)
    return best


def slab(j):
    b0 = A0 + (BMAX - A0) * j / NSLAB
    b1 = A0 + (BMAX - A0) * (j + 1) / NSLAB
    r = 1 / b1.sqrt()
    R = 1 / (A0 - A0 ** 2 / (4 * b0)).sqrt()
    # sanity conditions used in the monotonicity arguments
    assert 2 * PI * r * Z > arb("6.5")       # x > 6.5 => majorants decrease in t
    assert R < 2 * r
    w = W(R, Z)
    # K: concavity of the zero-shift plane sum F(0,z) for z >= Z
    sumB2 = shell_sum(lambda l: 8 * l * B(2, l * r, Z), r, Z, 1, 8)
    K = PI * (20 - 22 / Z ** 6) / Z ** 6 - sumB2
    vert2 = 2 * K * (Z / Y) ** 6
    # mu, a1, a2, T for n = 2
    mu = -cells_max(e_cell, r, R)
    J1 = cells_max(lambda x0, y0: W(x0, Z) * e_cell(x0, y0) / w, R, 2 * r)
    J2 = cells_max(lambda x0, y0: W(x0, Z) * e_cell(x0, y0) / w, 2 * r, 3 * r)
    a2 = J2
    t3 = upper(B(0, 3 * r, Z) / w)
    if t3 > a2:
        a2 = t3
    a1 = J1 if J1 > a2 else a2
    tail2 = shell_sum(lambda l: C(l) * B(0, l * r, Z) / w, r, Z, 3, 9)
    T = 2 * mu - 4 * a1 - 44 * a2 - tail2

    # even n >= 4 : horizontal cost  sum_l C_l (n/2)^2 B0(lr, nL)/w
    def even_cost(n):
        assert n * r > 2 * R
        z = n * L
        return shell_sum(lambda l: C(l) * arb(n // 2) ** 2 * B(0, l * r, z) / w, r, z, 1, 9)

    # odd n >= 3 : vertical (D^2) and horizontal (S) costs
    def odd_vert(n):
        z = n * L
        return shell_sum(lambda l: 8 * l * ((n * n + 1) * M(2, l * r, z) / 2
                                            + (n - 1) * M(1, l * r, z) / S_), r, z, 1, 10)

    def G1(jj, n):  # l = 1 bound of M_j(t_i, nH)/W(t_i, 2H)
        x = 2 * PI * r * n * L
        return ((arb(2) / n) ** arb("2.5") * (-2 * PI * r * (n - 2) * L).exp()
                * (2 * PI * R) ** jj
                * (P(2 + jj, x) + (PI * R / (n * L)) ** 3 * P(5 + jj, x) / 120))

    def odd_horiz(n):
        z = n * L
        assert n * 2 * r > 2 * R
        first = C(1) * ((n * n - 1) * G1(0, n) / 4 + S_ * (n - 1) * G1(1, n) / 2)
        rest = shell_sum(lambda l: C(l) * ((n * n - 1) * M(0, l * r, z) / w / 4
                                           + S_ * (n - 1) * M(1, l * r, z) / w / 2), r, z, 2, 10)
        return first + rest

    def nsum(fn, start, pw):
        tot = arb(0)
        n = start
        while n <= NMAX:
            tot += fn(n)
            n += 2
        # tail n > NMAX in steps of two: ratio <= ((n+2)/n)^pw exp(-4 pi r L)
        q = (arb(NMAX + 2) / NMAX) ** pw * (-4 * PI * r * L).exp()
        assert q < 1
        tot += fn(n) / (1 - q)
        return tot, fn(start)

    ev, ev4 = nsum(even_cost, 4, 3)
    oh, oh3 = nsum(odd_horiz, 3, 3)
    ov, ov3 = nsum(odd_vert, 3, 3)
    cS = T - ev - oh
    cD = vert2 - ov
    return dict(j=j, b0=b0, b1=b1, r=r, R=R, w=w, K=K, vert2=vert2, mu=mu, a1=a1, a2=a2,
                tail2=tail2, T=T, even=ev, even4=ev4, oddS=oh, oddS3=oh3, oddD=ov, oddD3=ov3,
                cS=cS, cD=cD)


def dec(e, down, digits=10):
    """exact endpoint e (arb point) as a decimal string with `digits` significant
    digits, rounded down (down=True) or up: the printed bound is safe."""
    man, ex = e.man_exp()                    # e = man * 2^ex exactly
    v = Fraction(int(man)) * Fraction(2) ** int(ex)
    if v == 0:
        return "0"
    k = digits - 1 - math.floor(math.log10(abs(v)))
    s = v * Fraction(10) ** k
    n = math.floor(s) if down else math.ceil(s)
    neg = n < 0; t = str(abs(n))
    if k > 0:
        t = t.rjust(k + 1, "0"); t = t[:-k] + "." + t[-k:]
    else:
        t = t + "0" * (-k)
    return ("-" if neg else "") + t


def show(x, digits=12):
    """midpoint (rounded to nearest, informative only) and an outward-rounded
    enclosure [lo, hi] with lo <= x <= hi."""
    return (x.str(digits, radius=False) + "  [" + dec(arb(x.lower()), True)
            + ", " + dec(arb(x.upper()), False) + "]")


if __name__ == "__main__":
    print("cells =", CELLS, " prec =", ctx.prec, " LMAX =", LMAX, " NMAX =", NMAX, " a0, bmax, L, U, slabs =", ARGS)
    allok = True
    minS = None; minD = None
    for j in range(NSLAB):
        d = slab(j)
        print("slab %d: b in [%s, %s]" % (j, d["b0"].str(6, radius=False), d["b1"].str(6, radius=False)))
        for k in ["r", "R", "w", "K", "vert2", "mu", "a1", "a2", "tail2", "T",
                  "even4", "even", "oddS3", "oddS", "oddD3", "oddD", "cS", "cD"]:
            print("   %-6s %s" % (k, show(d[k])))
        okS = d["cS"] > arb("0.04"); okD = d["cD"] > arb("0.69")
        print("   cS > 4/100: %s   cD > 69/100: %s   cS>0: %s  cD>0: %s" % (okS, okD, d["cS"] > 0, d["cD"] > 0))
        allok = allok and okS and okD
        lo_S = arb(d["cS"].lower()); lo_D = arb(d["cD"].lower())
        minS = lo_S if minS is None or lo_S < minS else minS
        minD = lo_D if minD is None or lo_D < minD else minD
    print("min over slabs: cS >= %s, cD >= %s" % (dec(minS, True), dec(minD, True)))
    print("ALL SLABS PASS (cS>4/100, cD>69/100):", allok)
