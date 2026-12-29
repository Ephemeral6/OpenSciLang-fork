"""Rigorous checks (Arb ball arithmetic, python-flint) for the 2D triangular-lattice local theorem.

  python3 cert_local2d.py ref                      reference energies E(R_a), E_tri
  python3 cert_local2d.py admiss FAM               free-orbit minorants phi_X(v) >= v^T M_X v on |v|<=rho
  python3 cert_local2d.py analytic FAM RCUT        validity of the analytic minorants, Rfree<|X|<=RCUT
  python3 cert_local2d.py tail FAM RCUT            tau >= (1/6) sum_{|X|>RF} mbar_X L_X^2
  python3 cert_local2d.py bloch FAM CPRIME         lambda_min(D(k) - c' g(k) I) >= 0 on the disc |k|<=4pi/(3a)

FAM is a json family (exact rationals): a, delta, Rfree, RF, free orbits (rep, N, M=[alpha,beta,gamma] in bond frame).
"""
import sys, os, json, math, time
from fractions import Fraction
from flint import arb, fmpq, ctx

ctx.prec = 80
NN = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def Q(x):
    f = Fraction(x)
    return arb(fmpq(f.numerator, f.denominator))


ARAD = Fraction(0)


def load(path):
    """the reference spacing is the ball A = [a - a_rad, a + a_rad]; every check holds for all spacings in A"""
    global ARAD
    F = json.load(open(path))
    F["aq"] = Fraction(F["a"]); F["dq"] = Fraction(F["delta"])
    ARAD = Fraction(F.get("a_rad", "0"))
    F["A"] = Q(F["aq"] - ARAD).union(Q(F["aq"] + ARAD))
    F["rho"] = 2 * Q(F["dq"]) * F["A"]
    return F


def norm2(m, n):
    return m * m + m * n + n * n


def labels(Rmax, aq, Rmin=0):
    """(m,n,N) with Rmin < |X| <= Rmax, decided exactly: |X|^2 = a^2 N, a, Rmin, Rmax rational"""
    aq = Fraction(aq); Rmax = Fraction(Rmax); Rmin = Fraction(Rmin)
    M = int(Rmax / (aq - ARAD) / Fraction(4, 5)) + 2
    out = []
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            N = norm2(m, n)
            ins = [N > 0 and Rmin ** 2 < b * b * N <= Rmax ** 2 for b in (aq - ARAD, aq + ARAD)]
            assert ins[0] == ins[1], "shell selection depends on the spacing inside the ball"
            if ins[0]:
                out.append((m, n, N))
    return out


# integer-label action of D6 (e1=(1,0), e2=(1/2, sqrt3/2))
def act(g, mn):
    r, f = g
    m, n = mn
    if f:
        m, n = m + n, -n
    for _ in range(r):
        m, n = -n, m + n
    return (m, n)


G12 = [(r, f) for r in range(6) for f in range(2)]


def Fp(p, q, y):
    """second divided difference of t^-p at (q,q,y): sum of positive terms, decreasing in y"""
    s = arb(0)
    for j in range(p):
        for i in range(p - j):
            s += q ** (-2 - j - i) * y ** (i - p + j)
    return s


def Kpt(q, y):
    return Fp(6, q, y) - 2 * Fp(3, q, y)


def wp(q):
    return -6 * q ** -7 + 6 * q ** -4


def lo(x):
    return arb(x.lower())


def hi(x):
    return arb(x.upper())


def union(a, b):
    return a.union(b)


def sq(x):
    l, u = x.lower(), x.upper()
    if l >= 0:
        return union(arb(l) * arb(l), arb(u) * arb(u))
    if u <= 0:
        return union(arb(l) * arb(l), arb(u) * arb(u))
    m = max(-l, u)
    return union(arb(0), arb(m) * arb(m))


# ---------------------------------------------------------------- reference energies
def cmd_ref(F=None):
    a = Q(Fraction(990193636287, 10**12)) if F is None else F["A"]
    def Z(t):  # sum' |p|^{-2t} over the unit triangular lattice = 6 zeta(t) L(t,chi_-3)
        t = arb(t)
        L = arb(3) ** (-t) * (arb.zeta(t, arb(1) / 3) - arb.zeta(t, arb(2) / 3))
        return 6 * arb.zeta(t) * L
    Z6, Z12 = Z(3), Z(6)
    Ea = (Z12 * a ** -12 - 2 * Z6 * a ** -6) / 2
    Et = -Z6 * Z6 / (2 * Z12)
    astar = (Z12 / Z6) ** (arb(1) / 6)
    print(f"a = {a}  a* = {astar}")
    if F is not None:
        print(f"reference-spacing ball of the family contains a*: {a.contains(astar)}")
    print(f"E(R_a) = {Ea}")
    print(f"E_tri  = {Et}")
    print(f"E(R_a) - E_tri = {Ea - Et}  (>= 0 by definition of E_tri)")


# ---------------------------------------------------------------- free orbit admissibility
def f_box(q, r, Mab, S, T):
    """lower bound of phi(s e)/s^2 - e^T M e over box (ball S, ball T); bond frame X=(r,0)"""
    al, be, ga = Mab
    c = T.cos()
    y = q + 2 * r * S * c + S * S
    yl, yu = lo(y), hi(y)
    if not (yl > 0):
        return arb(-1)
    Kb = union(Fp(6, q, yu) - 2 * Fp(3, q, yl), Fp(6, q, yl) - 2 * Fp(3, q, yu))
    P = sq(2 * r * c + S)
    quad = (al + be) / 2 + (al - be) / 2 * (2 * T).cos() + ga * (2 * T).sin()
    return wp(q) + Kb * P - quad


def admiss_orbit(F, o, maxdepth=40):
    q = F["A"] ** 2 * o["N"]; r = q.sqrt(); rho = F["rho"]
    Mab = [Q(x) for x in o["M"]]
    rhof = float(rho.upper()) * (1 + 1e-12)     # boxes cover [0, rhof] which contains [0, rho]
    th1 = 2 * math.pi * (1 + 1e-12)
    stack = []
    n0s, n0t = 8, 64
    # float box edges are exact in Arb and shared by adjacent boxes; the last edges are checked in Arb
    assert arb(rhof * n0s / n0s) >= hi(rho) and arb(th1 * n0t / n0t) > 2 * arb.pi()
    for i in range(n0s):
        for j in range(n0t):
            stack.append((rhof * i / n0s, rhof * (i + 1) / n0s, th1 * j / n0t, th1 * (j + 1) / n0t, 0))
    nbox = 0; dmax = 0; worst = 1e9
    while stack:
        s0, s1, t0, t1, d = stack.pop()
        S = union(arb(s0), arb(s1)); T = union(arb(t0), arb(t1))
        v = f_box(q, r, Mab, S, T)
        if v > 0:
            nbox += 1; dmax = max(dmax, d); worst = min(worst, float(v.lower()))
            continue
        if d >= maxdepth:
            return False, nbox, d, (s0, s1, t0, t1)
        if (s1 - s0) / rhof > (t1 - t0) / 6.3:
            sm = (s0 + s1) / 2
            stack += [(s0, sm, t0, t1, d + 1), (sm, s1, t0, t1, d + 1)]
        else:
            tm = (t0 + t1) / 2
            stack += [(s0, s1, t0, tm, d + 1), (s0, s1, tm, t1, d + 1)]
    return True, nbox, dmax, worst


def cmd_admiss(F):
    ok = True
    for o in F["orbits"]:
        t = time.time()
        res = admiss_orbit(F, o)
        info = f"smallest box lower bound={res[3]:.3e}" if res[0] else f"failing box (s0,s1,th0,th1)={res[3]}"
        print(f"orbit rep={o['rep']} N={o['N']} M={o['M']}: admissible={res[0]} boxes={res[1]} depth={res[2]} "
              f"{info} ({time.time() - t:.1f}s)")
        ok &= res[0]
    print("ALL FREE ORBITS ADMISSIBLE:", ok)
    return ok


# ---------------------------------------------------------------- analytic minorants
def analytic(F, N):
    """returns (g, k, valid) for M = g I + 4 k X X^T"""
    A, rho = F["A"], F["rho"]
    q = A * A * N; r = q.sqrt()
    eps = rho / (2 * r)
    yl = (r - rho) ** 2
    valid = (r - rho > 0) and (yl ** 3 - Q(Fraction(28, 10)) > 0)   # w''' >= 0 on [yl, inf)
    Klo = Kpt(q, yl)
    valid = valid and (Klo < 0)
    g = wp(q) + Klo * (1 + 1 / eps) * rho ** 2
    k = Klo * (1 + eps)
    return g, k, valid


def cmd_analytic(F, Rcut):
    Ns = sorted({N for (m, n, N) in labels(Rcut, F["aq"], F["Rfree"])})
    bad = [N for N in Ns if not analytic(F, N)[2]]
    print(f"analytic minorants for {len(Ns)} shells with Rfree={F['Rfree']} < |X| <= {Rcut} "
          f"(first shell N={Ns[0]}): all valid = {not bad} {bad[:5]}")
    # beyond Rcut: (r-rho)^6 >= 2.8 holds a fortiori; K_lo<0 because w''<0 on [(r-rho)^2, inf)
    return not bad


# ---------------------------------------------------------------- tail
def hexdist(m, n):
    return max(abs(m), abs(n), abs(m + n))


def cmd_tail(F, Rcut):
    A = F["A"]; rho = F["rho"]; RF = F["RF"]
    s = arb(0); cnt = 0
    cache = {}
    for (m, n, N) in labels(Rcut, F["aq"], RF):
        if N not in cache:
            g, k, valid = analytic(F, N)
            assert valid
            lam = g + 4 * k * A * A * N     # radial eigenvalue; tangential eigenvalue is g
            mbar = arb(0)                    # exact upper bound of max(0, -lam, -g)
            for c in (hi(-lam), hi(-g)):
                if c > mbar:
                    mbar = c
            cache[N] = mbar
        L = hexdist(m, n)
        s += cache[N] * L * L; cnt += 1
    # integral bound beyond Rcut: mbar <= C r^-8, L^2 <= (4/3) r^2/a^2,
    # sum_{|X|>R} |X|^-6 <= (2 pi/Acell) [u^-4/4 + ell u^-5/5], u = R - 2 ell, ell = a/sqrt3
    R = Q(Rcut)
    C = 12 * (2 + rho / R) ** 2 * (1 - rho / R) ** -10
    ell = A / arb(3).sqrt(); Acell = arb(3).sqrt() / 2 * A * A
    u = R - 2 * ell
    I = 2 * arb.pi() / Acell * (u ** -4 / 4 + ell * u ** -5 / 5)
    far = C * Q(Fraction(4, 3)) / (A * A) * I
    tau = (s + far) / 6
    print(f"tail: {cnt} bonds with RF={RF} < |X| <= {Rcut}: sum mbar L^2 = {s}; beyond Rcut <= {far}")
    print(f"tau <= {tau.upper()}")
    return tau


# ---------------------------------------------------------------- Bloch
def bond_mats(F):
    """list of (Xx, Xy, M00, M01, M11, normbound) for all |X| <= RF, as arb"""
    A = F["A"]; s3 = arb(3).sqrt()
    free = {(tuple(o["rep"])): [Q(x) for x in o["M"]] for o in F["orbits"]}
    out = []
    lab = labels(F["RF"], F["aq"])
    for (m, n, N) in lab:
        Xx = A * (m + arb(n) / 2); Xy = A * s3 / 2 * n
        r = (A * A * N).sqrt()
        ex, ey = Xx / r, Xy / r
        rep = None
        for rp in free:
            for g in G12:
                if act(g, rp) == (m, n):
                    rep, gg = rp, g
                    break
            if rep:
                break
        if rep is not None:
            al, be, ga = free[rep]
            sg = -1 if gg[1] else 1
            px, py = -ey, ex
            M00 = al * ex * ex + be * px * px + 2 * sg * ga * ex * px
            M01 = al * ex * ey + be * px * py + sg * ga * (ex * py + px * ey)
            M11 = al * ey * ey + be * py * py + 2 * sg * ga * ey * py
        else:
            assert F["aq"] ** 2 * N > Fraction(F["Rfree"]) ** 2, (m, n)
            g, k, valid = analytic(F, N)
            assert valid
            M00 = g + 4 * k * Xx * Xx; M01 = 4 * k * Xx * Xy; M11 = g + 4 * k * Xy * Xy
        nb = hi((M00 * M00 + 2 * M01 * M01 + M11 * M11).sqrt())   # exact upper bounds (arb points)
        out.append((Xx, Xy, M00, M01, M11, nb, hi(r)))
    return out


def lam_center(B, cp, t, th):
    T = arb(t); c = arb(th).cos(); s = arb(th).sin()
    p = arb(0); q = arb(0); d = arb(0); gsum = arb(0)
    for (Xx, Xy, M00, M01, M11, nb, r) in B:
        z = c * Xx + s * Xy
        h = z * z / 2 * (T * z / 2).sinc() ** 2
        p += h * M00; q += h * M01; d += h * M11
    for (Xx, Xy) in cp[2]:
        z = c * Xx + s * Xy
        gsum += z * z / 2 * (T * z / 2).sinc() ** 2
    p -= cp[0] * gsum; d -= cp[0] * gsum
    return (p + d) / 2 - (((p - d) / 2) ** 2 + q * q).sqrt()


def umin(x, y):
    """exact upper bound of min(x, y)"""
    x, y = hi(x), hi(y)
    return x if x < y else y


def umax(x, y):
    """exact upper bound of max(x, y)"""
    x, y = hi(x), hi(y)
    return y if x < y else x


def Lconsts(B, cp, a):
    # Arb upper bounds (nb, r, cp, a are exact upper bounds; all terms positive); cached per box edge
    from functools import lru_cache
    sixth = arb(1) / 6
    @lru_cache(maxsize=None)
    def Lt(t1):
        T = arb(t1)
        s = sum((nb * r ** 3 * umin(T * r / 12, sixth) for (*_, nb, r) in B), arb(0))
        return hi(s + cp * 6 * a ** 3 * umin(T * a / 12, sixth))
    @lru_cache(maxsize=None)
    def Lth(t0):
        m = (lambda r: r) if t0 == 0 else (lambda r: umin(r, 1 / arb(t0)))
        s = sum((nb * r * m(r) for (*_, nb, r) in B), arb(0))
        return hi(s + cp * 6 * a * m(a))
    return Lt, Lth


def bloch_strip(args):
    path, cps, j0, j1, nth, nt = args
    F = load(path); cpq = Q(cps)
    B = bond_mats(F)
    A = F["A"]; s3 = arb(3).sqrt()
    nnv = [(A * (m + arb(n) / 2), A * s3 / 2 * n) for (m, n) in NN]
    cp = (cpq, A, nnv)
    Lt, Lth = Lconsts(B, hi(cpq), hi(A))
    # box edges are floats (exact in Arb); adjacent boxes share the same float edge, so the cover is
    # contiguous from 0; the last edges are checked in Arb to reach 4pi/(3 b) for every b in A, and 2pi
    tmax = 4 * math.pi / (3 * float(A.lower())) * (1 + 1e-9)
    assert arb(tmax * nt / nt) > 4 * arb.pi() / (3 * lo(A))
    assert arb(2 * math.pi * (1 + 1e-12) * nth / nth) > 2 * arb.pi()
    nbox = 0; worst = 1e9; maxd = 0
    for j in range(j0, j1):
        th0, th1 = 2 * math.pi * (1 + 1e-12) * j / nth, 2 * math.pi * (1 + 1e-12) * (j + 1) / nth
        stack = [(tmax * i / nt, tmax * (i + 1) / nt, th0, th1, 0) for i in range(nt)]
        while stack:
            t0, t1, a0, a1, d = stack.pop()
            tc, ac = (t0 + t1) / 2, (a0 + a1) / 2
            lam = lam_center(B, cp, tc, ac)
            # exact distances from the (rounded) centre to the box edges, in Arb
            ht = umax(arb(t1) - arb(tc), arb(tc) - arb(t0))
            ha = umax(arb(a1) - arb(ac), arb(ac) - arb(a0))
            bound = lam - (Lt(t1) * ht + Lth(t0) * ha)
            if bound > 0:
                nbox += 1; worst = min(worst, float(lam.lower())); maxd = max(maxd, d)
                continue
            if d > 14:
                return (False, (t0, t1, a0, a1), nbox)
            tm, am = (t0 + t1) / 2, (a0 + a1) / 2
            stack += [(t0, tm, a0, am, d + 1), (tm, t1, a0, am, d + 1), (t0, tm, am, a1, d + 1), (tm, t1, am, a1, d + 1)]
    return (True, (worst, maxd), nbox)


def cmd_bloch(path, cps):
    from multiprocessing import Pool
    nproc = int(os.environ.get("NPROC", "14"))
    nth = int(os.environ.get("NTH", "720")); nt = int(os.environ.get("NT", "60"))
    chunks = []
    step = max(1, nth // (nproc * 4))
    for j in range(0, nth, step):
        chunks.append((path, cps, j, min(nth, j + step), nth, nt))
    t = time.time()
    with Pool(nproc) as P:
        res = P.map(bloch_strip, chunks)
    ok = all(r[0] for r in res)
    nbox = sum(r[2] for r in res)
    if ok:
        worst = min(r[1][0] for r in res); maxd = max(r[1][1] for r in res)
        print(f"Bloch: c'={cps}, {nbox} boxes cover t in [0, 4pi/(3a)], theta in [0, 2pi]; "
              f"min centre lambda {worst:.5f}, max depth {maxd}: PASS ({time.time() - t:.0f}s)")
    else:
        print("Bloch: FAIL", [r[1] for r in res if not r[0]][:3])
    return ok


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "ref":
        cmd_ref(load(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif cmd == "admiss":
        cmd_admiss(load(sys.argv[2]))
    elif cmd == "analytic":
        cmd_analytic(load(sys.argv[2]), float(sys.argv[3]))
    elif cmd == "tail":
        cmd_tail(load(sys.argv[2]), int(sys.argv[3]))
    elif cmd == "bloch":
        cmd_bloch(sys.argv[2], sys.argv[3])
    elif cmd == "point":   # negative control: lambda_min((D - c' g I)/t^2) at one wave vector (t, theta in degrees)
        F = load(sys.argv[2]); cpq = Q(sys.argv[3]); A = F["A"]; s3 = arb(3).sqrt()
        nnv = [(A * (m + arb(n) / 2), A * s3 / 2 * n) for (m, n) in NN]
        t, th = float(sys.argv[4]), math.radians(float(sys.argv[5]))
        lam = lam_center(bond_mats(F), (cpq, A, nnv), t, th)
        print(f"c'={sys.argv[3]}, t={t}, theta={sys.argv[5]} deg: lambda_min((D - c' g I)/t^2) = {lam}; negative: {lam < 0}")
