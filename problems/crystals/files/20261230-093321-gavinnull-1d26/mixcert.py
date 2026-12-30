"""Independent Arb (python-flint) check of the constants used in section 3 of
J. Dambock's pressure theorem (commit e3108b1, layers/pressure.md, sums.md (C),
gaps.md concavity and (G1)), and of the zero-pressure pure-branch comparison.

Method (differs from the original, which sums in real space with rationals):
every layer sum is written by Poisson summation as a Fourier-Bessel series
  L_n(c,Z) = sum_v (|v+c|^2+Z^2)^-n
           = pi Z^(2-2n)/(A(n-1)) + (1/A) sum_{k!=0} F_n(|k|,Z) cos(k.c),
  F_n(K,Z) = 2 pi/(n-1)! (K/2Z)^(n-1) K_{n-1}(K Z),
for the unit triangular lattice (A = sqrt3/2, |k| = (4pi/sqrt3) sqrt(m^2-ml+l^2)).
Bessel values are Arb enclosures; reciprocal rings beyond R are bounded with
K_nu(x) <= sqrt(pi/2x) exp(-x + nu^2/2x) and a ratio-1/2 geometric tail.

Usage: python3 mixcert.py [C|conc|G1|pure|neg|all]
"""
import sys
from flint import arb, ctx

ctx.prec = 160
PI = arb.pi()
S3 = arb(3).sqrt()
A = S3 / 2
DEL = (arb(2) / 3).sqrt()
K0 = 4 * PI / S3
FACT = [1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880]
Y0 = arb(14) / 100          # y = a^6 threshold 0.14
TLO, THI = arb(95) / 100, arb(105) / 100

# ---------------------------------------------------------------- reciprocal rings
def groups(R):
    """{r: [(N, cw, count)]}, cw = cos(k.w) in {1, -1/2}, w=(e1+e2)/3."""
    out = {}
    for m in range(-R, R + 1):
        for l in range(-R, R + 1):
            r = max(abs(m), abs(l), abs(m - l))
            if r == 0 or r > R:
                continue
            N = m * m - m * l + l * l
            cw = 1 if (m + l) % 3 == 0 else -1
            key = (N, cw)
            out.setdefault(r, {}).setdefault(key, 0)
            out[r][key] += 1
    for r in out:
        assert sum(out[r].values()) == 6 * r
    return {r: sorted((N, cw, c) for (N, cw), c in out[r].items()) for r in out}

RMAX = 18
GR = groups(RMAX)
KCACHE = {}

def Kof(N):
    if N not in KCACHE:
        KCACHE[N] = K0 * arb(N).sqrt()
    return KCACHE[N]

def F(n, K, Z):
    return 2 * PI / FACT[n - 1] * (K / (2 * Z)) ** (n - 1) * (K * Z).bessel_k(n - 1)

def Fmaj(n, K, Z, Kexp=None):
    """analytic upper bound of F_n; Kexp = lower bound of K used in the exponential."""
    if Kexp is None:
        Kexp = K
    x = Kexp * Z
    nu = n - 1
    return 2 * PI / FACT[n - 1] * (K / (2 * Z)) ** (n - 1) * (PI / (2 * x)).sqrt() * (-x + arb(nu * nu) / (2 * x)).exp()

def ring_tail(n, R, Z, zpow=0):
    """bound for sum over rings r>R of 6r * Z^zpow * F_n (per unit weight)."""
    def term(r):
        return 6 * r * Z ** zpow * Fmaj(n, K0 * r, Z, Kexp=2 * PI * r)
    t1 = term(R + 1)
    # ratio(r -> r+1) <= ((R+2)/(R+1))^(n-1/2) * exp(-2 pi Z)
    ratio = (arb(R + 2) / (R + 1)) ** (arb(2 * n - 1) / 2) * (-2 * PI * Z).exp()
    assert ratio.upper() < 0.5, ("ratio", n, R, Z)
    return 2 * t1

def ivl0(T):
    """the interval [0, T] for T >= 0."""
    return arb(0).union(T)

def default_R(Z):
    # enough rings that exp(-2 pi R Z) is below 1e-40
    zl = float(Z.lower())
    return max(2, min(RMAX, int(15.0 / zl) + 2))

# ---------------------------------------------------------------- (C) quantities
def osc_diff(n, Z, R=None):
    """L_n(0,Z) - L_n(w,Z) = (1/A) sum (1-cw) F_n  (all terms >= 0)."""
    if R is None:
        R = default_R(Z)
    s = arb(0)
    for r in range(1, R + 1):
        for N, cw, c in GR[r]:
            if cw == 1:
                continue
            s += c * arb(3) / 2 * F(n, Kof(N), Z)
    s += ivl0(arb(3) / 2 * ring_tail(n, R, Z))
    return s / A

def a_j(j, t):
    return osc_diff(6, j * DEL * t)

def b_j(j, t):
    return 2 * osc_diff(3, j * DEL * t)

def diff_majorant(n, Z):
    """upper bound of L_n(0,Z)-L_n(w,Z) valid and decreasing in Z (all rings analytic)."""
    return arb(3) / 2 * ring_tail(n, 0, Z) / A

def check_C(mesh=400):
    print("== (C) of sums.md: registry costs D_j = y b_j - a_j, t in [0.95,1.05]")
    ts = [TLO + (THI - TLO) * k / mesh for k in range(mesh + 1)]
    a2 = [a_j(2, t) for t in ts]
    b2 = [b_j(2, t) for t in ts]
    a3 = [a_j(3, t) for t in ts]
    b3 = [b_j(3, t) for t in ts]
    # a_j, b_j decrease in t: on [t0,t1] use a(t1) - y b(t0) etc.
    c1 = min(((a2[k + 1] - Y0 * b2[k]).lower() for k in range(mesh)))
    c3 = min(((b3[k + 1] - a3[k] / Y0).lower() for k in range(mesh)))
    print("  y<=0.14 : min_t (-D_2) >= a_2(t1) - 0.14 b_2(t0) >=", c1)
    print("            claim -D_2 > 1e-5 :", c1 > 1e-5)
    print("  y>=0.14 : min_t D_3/y >= b_3(t1) - a_3(t0)/0.14 >=", c3)
    print("            claim D_3 > 2e-7 y :", c3 > 2e-7)
    # pointwise values (for margins)
    pm1 = min(float((a2[k] - Y0 * b2[k]).mid()) for k in range(mesh + 1))
    pm3 = min(float((b3[k] - a3[k] / Y0).mid()) for k in range(mesh + 1))
    print("  mesh minima (y=0.14): -D_2 = %.6e ; D_3/y = %.6e" % (pm1, pm3))
    # tails at t = 0.95 (a_j, b_j decreasing)
    J = 12
    s2 = arb(0)
    s4 = arb(0)
    for j in range(3, J + 1):
        aj, bj = a_j(j, TLO), b_j(j, TLO)
        s2 += (j - 1) * (aj + Y0 * bj)
        if j >= 4:
            s4 += j * (bj + aj / Y0)
    # j > J: majorants decreasing; ratio j->j+1 <= ((j+1)/j) exp(-2 pi delta 0.95) < 1/2
    rj = (arb(J + 2) / (J + 1)) * (-2 * PI * DEL * TLO).exp()
    assert rj.upper() < 0.5
    Zt = (J + 1) * DEL * TLO
    m6, m3 = diff_majorant(6, Zt), 2 * diff_majorant(3, Zt)
    s2 += ivl0(2 * J * (m6 + Y0 * m3))
    s4 += ivl0(2 * (J + 1) * (m3 + m6 / Y0))
    print("  y<=0.14 : sum_{j>=3} (j-1) sup|D_j| <=", s2.upper(), " claim < 2e-6 :", s2.upper() < 2e-6)
    print("  y>=0.14 : sum_{j>=4} j sup|D_j| / y <=", s4.upper(), " claim < 3e-8 :", s4.upper() < 3e-8)
    print("  net y>=0.14 gain per rho: D_3/(2y) - sum_{j>=4} j sup|D_j|/y >=", (c3 / 2 - s4.upper()))
    return c1 > 1e-5 and c3 > 2e-7 and s2.upper() < 2e-6 and s4.upper() < 3e-8

# ---------------------------------------------------------------- concavity, y >= 0.14
def osc_d2_majorant(n, Z, R=None):
    """upper bound for |d^2/dZ^2 (oscillatory part of L_n(c,Z))|, any shift c.
    d_Z F_n = -2nZ F_{n+1}, so |F_n''| <= 2n F_{n+1} + 4n(n+1) Z^2 F_{n+2}.
    Uses the analytic Bessel bound on every term, so Z^6 * value is decreasing in Z
    (each term is C Z^p exp(-K Z + nu^2/(2KZ)) with p <= 3.5 < K Z)."""
    if R is None:
        R = default_R(Z)
    s = arb(0)
    for r in range(1, R + 1):
        for N, cw, c in GR[r]:
            K = Kof(N)
            s += c * (2 * n * Fmaj(n + 1, K, Z) + 4 * n * (n + 1) * Z * Z * Fmaj(n + 2, K, Z))
    s += 2 * n * ring_tail(n + 1, R, Z) + 4 * n * (n + 1) * ring_tail(n + 2, R, Z, zpow=2)
    return s / A

def conc_check(y0, Z0):
    """G'' / (j delta)^2 <= 22 pi Z^-12/A + O6 - y (20 pi Z^-6/A - 2 O3); need < 0 for all y >= y0, Z >= Z0.
    Multiply by Z^6: LHS(Z) = 22 pi Z^-6/A + Z^6 O6 + 2 y0 Z^6 O3 is decreasing, so Z = Z0 suffices,
    provided beta(Z) = 20 pi/A - 2 Z^6 O3 > 0 (also increasing in Z)."""
    O6 = osc_d2_majorant(6, Z0)
    O3 = osc_d2_majorant(3, Z0)
    lhs = 22 * PI / A * Z0 ** -6 + Z0 ** 6 * O6 + 2 * y0 * Z0 ** 6 * O3
    rhs = 20 * y0 * PI / A
    beta = 20 * PI / A - 2 * Z0 ** 6 * O3
    return lhs, rhs, beta, Z0 ** 6 * O6, Z0 ** 6 * O3

def check_conc():
    print("== concavity of G_{j,c}(t) in t for y >= 0.14, j >= 2, all shifts c (gaps.md)")
    Z0 = 2 * DEL * TLO
    lhs, rhs, beta, o6, o3 = conc_check(Y0, Z0)
    print("  Z0 = 2 delta 0.95 =", Z0.str(12))
    print("  Z0^6*O6 <=", o6.upper(), " Z0^6*O3 <=", o3.upper())
    print("  22 pi Z0^-6/A + Z0^6 (O6 + 0.28 O3) <=", lhs.upper(), " < 2.8 pi/A =", rhs.lower(), ":", lhs.upper() < rhs.lower())
    print("  beta = 20 pi/A - 2 Z0^6 O3 >=", beta.lower(), "> 0 :", beta.lower() > 0)
    ok = lhs.upper() < rhs.lower() and beta.lower() > 0
    # margin: G''/(j delta)^2 <= Z0^-6 (lhs - y*beta/...) ; report the bound at y = 0.14
    print("  => G''_{j,c}(t) < 0 for every j>=2, t in I, c, y>=0.14 :", ok)
    return ok

# ---------------------------------------------------------------- (G1), 0 <= y <= 0.14
def d2L_w(n, Z, R=None):
    """second Z-derivative of L_n(w,Z), enclosure (Z may be a ball)."""
    if R is None:
        R = default_R(Z)
    s = arb(0)
    for r in range(1, R + 1):
        for N, cw, c in GR[r]:
            K = Kof(N)
            w = arb(1) if cw == 1 else arb(-1) / 2
            s += c * w * (-2 * n * F(n + 1, K, Z) + 4 * n * (n + 1) * Z * Z * F(n + 2, K, Z))
    tail = 2 * n * ring_tail(n + 1, R, Z) + 4 * n * (n + 1) * ring_tail(n + 2, R, Z, zpow=2)
    s += arb(0, 0).union(tail).union(-tail)
    zero = 2 * (2 * n - 1) * PI * Z ** (-2 * n) / A
    return zero + s / A

def check_G1(pieces=400):
    print("== (G1) of gaps.md, 0 <= y <= 0.14")
    worst = None
    for k in range(pieces):
        t0 = TLO + (THI - TLO) * k / pieces
        t1 = TLO + (THI - TLO) * (k + 1) / pieces
        tb = t0.union(t1)
        Z = DEL * tb
        L6, L3 = d2L_w(6, Z), d2L_w(3, Z)
        for y in (arb(0), Y0):
            g = DEL ** 2 * (L6 - 2 * y * L3)
            v = g.lower()
            if worst is None or v < worst[0]:
                worst = (v, float(tb.mid()), float(y.mid()))
    print("  inf G''_{1,w} over t in I, y in {0,0.14} (linear in y) >=", worst[0], " at t~%.4f y=%.2f" % worst[1:])
    ok1 = worst[0] > 106
    print("  claim > 106 :", ok1)
    # j >= 2: -G'' <= (j delta)^2 [ -22 pi Z1^-12/A + O6(Z0) + 2y (10 pi Z0^-6/A + O3(Z0)) ]_+, y = 0.14
    J = 40
    tot = arb(0)
    rows = []
    for j in range(2, J + 1):
        Z0, Z1 = j * DEL * TLO, j * DEL * THI
        val = -22 * PI / A * Z1 ** -12 + osc_d2_majorant(6, Z0) + 2 * Y0 * (10 * PI / A * Z0 ** -6 + osc_d2_majorant(3, Z0))
        u = val.upper()
        u = u if u > 0 else 0
        term = (j * DEL) ** 2 * u
        tot += term
        if j <= 5:
            rows.append((j, term.upper()))
    Zt = (J + 1) * DEL * TLO
    c41 = Zt ** 6 * (osc_d2_majorant(6, Zt) + 2 * Y0 * osc_d2_majorant(3, Zt))
    # sum_{j>J} (j delta)^2 (2.8 pi/A + c41) (j delta 0.95)^-6 <= (...) delta^-4 0.95^-6 / (3 J^3)
    tail = (2 * Y0 * 10 * PI / A + c41) * DEL ** -4 * TLO ** -6 / (3 * arb(J) ** 3)
    tot += tail
    for j, v in rows:
        print("    j=%d : sup(-G'')_+ <= %s" % (j, v))
    print("  sum_{j>=2} sup (-G''_{j,c})_+ <=", tot.upper(), " claim < 6 :", tot.upper() < 6)
    return ok1 and tot.upper() < 6

# ---------------------------------------------------------------- pure branches at P = 0
def Rn(n):
    """(1/2) sum_{v != 0} |v|^-2n over the unit triangular lattice = 3 zeta(n) L(n, chi_-3)."""
    s = arb(n)
    L = (s.zeta(arb(1) / 3) - s.zeta(arb(2) / 3)) / arb(3) ** n
    return 3 * s.zeta() * L

def L_osc(n, Z, like, R=None):
    """oscillatory part of L_n(c,Z): c = 0 (like) or w (unlike)."""
    if R is None:
        R = default_R(Z)
    s = arb(0)
    for r in range(1, R + 1):
        for N, cw, c in GR[r]:
            w = arb(1) if (like or cw == 1) else arb(-1) / 2
            s += c * w * F(n, Kof(N), Z)
    tail = ring_tail(n, R, Z)
    s += arb(0).union(tail).union(-tail)
    return s / A

def S_branch(n, t, period, J=30):
    """S_n(t) = R_n + sum_{j>=1} L_n(c_j, j delta t), c_j = 0 iff period | j."""
    zeta = arb(2 * n - 2).zeta()
    s = Rn(n) + PI * (DEL * t) ** (2 - 2 * n) * zeta / (A * (n - 1))
    for j in range(1, J + 1):
        s += L_osc(n, j * DEL * t, j % period == 0)
    # j > J: |osc| <= ring_tail(n,0,Z)/A, decreasing geometric in j (ratio < 1/2)
    Zt = (J + 1) * DEL * t
    tl = 2 * ring_tail(n, 0, Zt) / A
    s += arb(0).union(tl).union(-tl)
    return s

def AB(t, period):
    S6 = S_branch(6, t, period)
    S3 = S_branch(3, t, period)
    return t ** 4 * S6, 2 * t ** 2 * S3

def check_pure(pieces=200):
    print("== pure branches at P = 0 (sums.md section 4 table, pressure.md section 1)")
    one = arb(1)
    AH, BH = AB(one, 2)
    AF, BF = AB(one, 3)
    print("  R_6 =", Rn(6).str(16), " 2R_3 =", (2 * Rn(3)).str(16))
    print("  A_H(1) =", AH.str(18), " B_H(1) =", BH.str(18))
    print("  A_F(1) =", AF.str(18), " B_F(1) =", BF.str(18))
    eH = -BH ** 2 / (4 * AH)
    eF1 = -BF ** 2 / (4 * AF)
    print("  HCP branch at t=1, optimal scale: -B^2/(4A) =", eH.str(15))
    print("  FCC at t=1, optimal scale:        -B^2/(4A) =", eF1.str(15))
    tab = {"A_H": ("6.066146884549458", "6.066146884549459"), "B_H": ("14.454897277841617", "14.454897277841618"),
           "A_F": ("6.065940098272289", "6.065940098272290"), "B_F": ("14.453921043744471", "14.453921043744472")}
    inside = True
    for name, val in (("A_H", AH), ("B_H", BH), ("A_F", AF), ("B_F", BF)):
        lo, hi = (arb(s) for s in tab[name])
        ok = bool(val.lower() >= lo.lower() and val.upper() <= hi.upper())
        inside = inside and ok
        print("  %s(1) inside the sums.md enclosure [%s, %s]: %s" % (name, tab[name][0], tab[name][1], ok))
    if pieces <= 0:
        return inside
    # FCC branch over all t in I: lower bound of -B_F(t)^2/(4 A_F(t)) on t-balls
    lo_all = None
    todo = [(TLO + (THI - TLO) * k / pieces, TLO + (THI - TLO) * (k + 1) / pieces) for k in range(pieces)]
    nev = 0
    target = eH.upper()
    while todo:
        t0, t1 = todo.pop()
        tb = t0.union(t1)
        Af, Bf = AB(tb, 3)
        nev += 1
        v = (-Bf ** 2 / (4 * Af)).lower()
        if v > target:
            lo_all = v if lo_all is None or v < lo_all else lo_all
        else:
            if float((t1 - t0).mid()) < 1e-7:
                print("  FAILED piece", t0, t1, v)
                return False
            tm = (t0 + t1) / 2
            todo += [(t0, tm), (tm, t1)]
    print("  FCC branch, every t in [0.95,1.05], optimal scale: energy >=", lo_all, "(%d t-balls)" % nev)
    print("  > HCP-branch value at t=1 :", lo_all > target)
    return inside and lo_all > target

# ---------------------------------------------------------------- negative controls
def check_neg():
    print("== negative controls (each should report False)")
    mesh = 400
    ts = [TLO + (THI - TLO) * k / mesh for k in range(mesh + 1)]
    pm3 = min(float((b_j(3, t) - a_j(3, t) / Y0).mid()) for t in ts)
    print("  pointwise min_t D_3/y at y=0.14 = %.6e ; claim with 1.01x this value holds:" % pm3,
          all((b_j(3, ts[k + 1]) - a_j(3, ts[k]) / Y0).lower() > 1.01 * pm3 for k in range(mesh)))
    for y in (arb(7) / 100, arb(5) / 100):
        lhs, rhs, beta, _, _ = conc_check(y, 2 * DEL * TLO)
        print("  concavity check with y >= %.2f instead of 0.14:" % float(y.mid()), bool(lhs.upper() < rhs.lower() and beta.lower() > 0))
    # D_3 = y b_3 - a_3 changes sign at y = a_3/b_3; the y >= 0.14 branch needs D_3 > 0
    for t in (TLO, arb(1), THI):
        yc = a_j(3, t) / b_j(3, t)
        print("  D_3 < 0 for y < a_3/b_3 = %.6f at t = %.2f" % (float(yc.mid()), float(t.mid())))
    print("  D_3 > 2e-7 y at y = 0.06, t = 0.95:", (b_j(3, TLO) - a_j(3, TLO) / (arb(6) / 100)).lower() > 2e-7)

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    res = {}
    if what in ("C", "all"):
        res["C"] = check_C()
    if what in ("conc", "all"):
        res["conc"] = check_conc()
    if what in ("G1", "all"):
        res["G1"] = check_G1()
    if what in ("pure", "all"):
        res["pure"] = check_pure(0)
    if what in ("neg", "all"):
        check_neg()
    print("RESULT", res)
