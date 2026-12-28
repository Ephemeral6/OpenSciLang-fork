#!/usr/bin/env python3
"""Independent rigorous check of a two-point dual certificate (shells + ramps + uniform ball).

mu = delta_0 + lam*(nu - D/(4pi) 1_{|x|<R} dx),  nu = sum w_i sigma_{r_i} + sum a_j rho_j,
rho_j has radial density (2/h) r dr on [b_j - h, b_j] (radial mass element of nu).
F(k) = 1 + lam*G(k),  G(k) = int sinc(k r) dm(r)  (m = radial signed measure of nu - ball).
Checks F(k) > eta for all k >= 0 and prints exact A6, A12, E(1), E*, E*/(1-eta).

usage: lpcheck.py cert.json ETA (fraction, e.g. 29999/1000000000000) [--procs P] [--lamscale p/q]
Requires python-flint (Arb).
"""
import json, sys, time, math
from fractions import Fraction as Fr
from multiprocessing import Pool
from flint import arb, arb_mat, arb_poly, ctx

PREC = 160
NT = 20          # Taylor order in region B
NA = 60          # number of even moments in region A
K0 = Fr(1, 4)    # region A = [0, K0]


def load(path, lamscale=Fr(1)):
    d = json.load(open(path))
    c = {'R': Fr(d['R']), 'D': Fr(d['D']), 'lam': Fr(d['lam']) * lamscale, 'h': Fr(d['h']),
         'shells': [(Fr(r), Fr(w)) for r, w in zip(d['radii'], d['weights'])],
         'ramps': [(Fr(b), Fr(a)) for b, a in zip(d['ramp_ends'], d['ramp_coef'])]}
    h = c['h']
    assert c['lam'] > 0 and c['D'] >= 0 and h > 0
    assert all(r > 0 and w >= 0 for r, w in c['shells'])
    assert all(b - h > 0 and a >= 0 for b, a in c['ramps'])
    # merged cosine coefficients for k^-2 * sum C_x cos(kx)
    C = {}
    for b, a in c['ramps']:
        C[b - h] = C.get(b - h, 0) + 2 * a / h
        C[b] = C.get(b, 0) - 2 * a / h
    C[c['R']] = C.get(c['R'], 0) + c['D'] * c['R']
    c['C'] = sorted((x, v) for x, v in C.items() if v != 0)
    return c


def moment(c, n, absval=False):
    """int r^n dm(r) for the radial signed measure m (exact)."""
    h, R, D = c['h'], c['R'], c['D']
    s = sum(w * r ** n for r, w in c['shells'])
    for b, a in c['ramps']:
        s += a * 2 / h * (b ** (n + 2) - (b - h) ** (n + 2)) / (n + 2)
    ball = D * R ** (n + 3) / (n + 3)
    return s + ball if absval else s - ball


def energies(c, eta):
    h, R, D, lam = c['h'], c['R'], c['D'], c['lam']
    def A(n):
        s = sum(w * r ** (-n) for r, w in c['shells'])
        for b, a in c['ramps']:
            s += a * 2 / h * ((b - h) ** (2 - n) - b ** (2 - n)) / (n - 2)
        return s + D * R ** (3 - n) / (n - 3)
    A6, A12 = A(6), A(12)
    E1 = lam * (A12 - 2 * A6) / 2
    Es = -lam * A6 ** 2 / (2 * A12)
    assert E1 - Es == lam * (A6 - A12) ** 2 / (2 * A12)
    return A6, A12, E1, Es, Es / (1 - eta)


def up12(q):
    return math.ceil(q * 10 ** 12)  # integer, value = this / 1e12, rounded toward +inf


def fmt12(n):
    s = '-' if n < 0 else ''
    n = abs(n)
    return f"{s}{n // 10**12}.{n % 10**12:012d}"


def A_(q):
    return arb(q.numerator) / arb(q.denominator)


def toarb(v):
    return A_(v) if isinstance(v, (Fr, int)) else v


# ---------------- polynomial lower bound by bisection ----------------
def poly_lb(poly, s0, u, depth, maxdepth, stats):
    """Prove poly(s) > 0 for s in [s0-u, s0+u]. Returns (ok, minlb, where)."""
    q = poly(arb_poly([toarb(s0), 1])).coeffs()
    q = q + [arb(0)] * (3 - len(q))
    ua = toarb(u)
    tail = arb(0)
    for n in range(3, len(q)):
        tail += abs(q[n]) * ua ** n
    b1 = -abs(q[1]) * ua
    m2 = (-q[2]).upper()
    if m2 > 0:
        b1 = b1 - m2 * ua ** 2
    best = b1.lower()
    if q[2].lower() > 0:
        b2 = (-(q[1] ** 2) / (4 * q[2])).lower()
        best = max(best, b2)
    lb = (q[0] + best - tail).lower()
    if lb > 0:
        stats['leaves'] += 1
        stats['maxdepth'] = max(stats['maxdepth'], depth)
        return True, lb, s0
    if q[0].upper() < 0:
        return False, q[0].upper(), s0
    if depth >= maxdepth:
        return False, lb, s0
    ok1, m1, w1 = poly_lb(poly, s0 - u / 2, u / 2, depth + 1, maxdepth, stats)
    if not ok1:
        return ok1, m1, w1
    ok2, m2, w2 = poly_lb(poly, s0 + u / 2, u / 2, depth + 1, maxdepth, stats)
    if not ok2:
        return ok2, m2, w2
    return True, min(m1, m2), (w1 if m1 < m2 else w2)


# ---------------- region B worker ----------------
G = {}


def init(path, lamscale, eta):
    ctx.prec = PREC
    c = load(path, lamscale)
    G['c'] = c
    G['eta'] = A_(eta)
    G['lam'] = A_(c['lam'])
    groups = []
    # (multiplier power p, kind, list of (coef, freq)); P(k) = (1-eta)k^3 + lam*sum k^p * sum coef*trig(freq k)
    groups.append((2, 'sin', [(w / r, r) for r, w in c['shells']]))
    groups.append((1, 'cos', [(v, x) for x, v in c['C']]))
    groups.append((0, 'sin', [(-c['D'], c['R'])]))
    G['groups'] = []
    fact = [math.factorial(n) for n in range(NT + 1)]
    for p, kind, terms in groups:
        n = len(terms)
        pw = arb_mat(NT, n)
        Mabs = Fr(0)
        for j, (co, x) in enumerate(terms):
            ca, xa = A_(co), A_(x)
            for i in range(NT):
                pw[i, j] = ca * xa ** i / fact[i]
            Mabs += abs(co) * x ** NT
        G['groups'].append((p, kind, [A_(x) for co, x in terms], pw, A_(Mabs) / fact[NT]))


def taylor_poly(cmid, w):
    """Polynomial T(t) with P(cmid+t) >= T(t) - 0 on |t|<=w (remainder already subtracted)."""
    lam, eta = G['lam'], G['eta']
    ca = arb(cmid)
    tot = arb_poly([0])
    rem = arb(0)
    wa = arb(w)
    for p, kind, xs, pw, Mn in G['groups']:
        n = len(xs)
        sc = arb_mat(n, 2)
        for j, x in enumerate(xs):
            s, co = (ca * x).sin_cos()
            sc[j, 0] = co
            sc[j, 1] = s
        r = pw * sc   # NT x 2 : sum coef x^i/i! cos, sin
        coeffs = []
        for i in range(NT):
            Cc, Ss = r[i, 0], r[i, 1]
            if kind == 'cos':
                v = [Cc, -Ss, -Cc, Ss][i % 4]
            else:
                v = [Ss, Cc, -Ss, -Cc][i % 4]
            coeffs.append(v)
        mult = arb_poly([ca, 1]) ** p if p > 0 else arb_poly([1])
        tot += mult * arb_poly(coeffs)
        rem += (ca + wa) ** p * Mn * wa ** NT
    P = (1 - eta) * arb_poly([ca, 1]) ** 3 + lam * tot
    rem = lam * rem
    return P - arb_poly([rem]), P


def cellB(args):
    cmid, w = args
    T, P = taylor_poly(A_(cmid), A_(w))
    stats = {'leaves': 0, 'maxdepth': 0}
    ok, lb, where = poly_lb(T, Fr(0), w, 0, 40, stats)
    # approximate F at centre (float diagnostic)
    Fc = float((P.coeffs()[0] / A_(cmid) ** 3 + G['eta']).mid())
    return ok, float(cmid), float(lb), float(cmid) + float(toarb(where).mid()), stats['leaves'], stats['maxdepth'], Fc


def F_direct(c, k, eta_shift=0):
    """F(k) evaluated directly from closed form G (arb), k > 0."""
    k = arb(k) if not isinstance(k, arb) else k
    lam = A_(c['lam'])
    g = arb(0)
    for r, w in c['shells']:
        ra = A_(r)
        g += A_(w) * (k * ra).sin() / (k * ra)
    s2 = arb(0)
    for x, co in c['C']:
        s2 += A_(co) * (k * A_(x)).cos()
    g += s2 / k ** 2 - A_(c['D']) * (k * A_(c['R'])).sin() / k ** 3
    return 1 + lam * g


def main():
    path = sys.argv[1]
    eta = Fr(sys.argv[2])
    procs = 1
    lamscale = Fr(1)
    if '--procs' in sys.argv:
        procs = int(sys.argv[sys.argv.index('--procs') + 1])
    if '--lamscale' in sys.argv:
        lamscale = Fr(sys.argv[sys.argv.index('--lamscale') + 1])
    ctx.prec = PREC
    t0 = time.time()
    c = load(path, lamscale)
    lam, R, D = c['lam'], c['R'], c['D']
    print(f"cert {path.split('/')[-1]}  shells {len(c['shells'])} ramps {len(c['ramps'])} R {R} h {c['h']} "
          f"D {float(D):.9f} lam {float(lam):.12f} eta {eta} ({float(eta):.6e}) lamscale {lamscale}")
    G0 = moment(c, 0)
    print(f"G(0) = {float(G0):.12f}   F(0) = {float(1 + lam * G0):.9e}   (exact sign of F(0)-eta: {1 + lam * G0 - eta > 0})")
    # tail
    S = sum(w / r for r, w in c['shells'])
    T = sum(abs(v) for x, v in c['C'])
    assert sum(v for x, v in c['C']) == D * R
    K = 1
    while not (lam * (S / K + T / K ** 2 + D / K ** 3) < 1 - eta):
        K += 1
    print(f"tail: S = {float(S):.6f}, T = sum|C_x| = {float(T):.4f}; lam(S/k+T/k^2+D/k^3) < 1-eta for k >= K = {K}")
    # region A
    rem = lam * moment(c, 2 * NA, True) * K0 ** (2 * NA) / math.factorial(2 * NA + 1)
    coef = [Fr(0)] * (2 * NA)
    coef[0] = 1 - eta + lam * G0 - rem
    for m in range(1, NA):
        coef[2 * m] = lam * (-1) ** m * moment(c, 2 * m) / math.factorial(2 * m + 1)
    PA = arb_poly([A_(q) for q in coef])
    stats = {'leaves': 0, 'maxdepth': 0}
    ncellA = 16
    hw = K0 / (2 * ncellA)
    minA = None
    for i in range(ncellA):
        cm = hw * (2 * i + 1)
        ok, lb, where = poly_lb(PA, cm, hw, 0, 40, stats)
        if not ok:
            print(f"REGION A FAILED near k = {float(toarb(where).mid())}")
            return
        minA = float(lb) if minA is None else min(minA, float(lb))
    print(f"region A [0, {K0}]: moment series (N={NA}, remainder {float(rem):.2e}) proves F - eta > 0; "
          f"{stats['leaves']} leaves, max depth {stats['maxdepth']}, min leaf lower bound {minA:.3e}")
    # cross-check series vs closed form at k = 0.2
    kk = Fr(1, 5)
    ser = sum(coef[n] * kk ** n for n in range(len(coef))) + eta + rem
    print(f"cross-check k=0.2: series F = {float(ser):.15f}, closed form F = {F_direct(c, A_(kk))}")
    # region B
    xmax = max([R] + [x for x, v in c['C']] + [r for r, w in c['shells']])
    w = Fr(1, 2) / Fr(math.ceil(xmax))
    cells = []
    k = K0
    while k < K:
        cells.append((k + w, w))
        k += 2 * w
    print(f"region B [{K0}, {k}] : {len(cells)} cells of half-width {w}, Taylor order {NT}, prec {PREC}")
    with Pool(procs, initializer=init, initargs=(path, lamscale, eta)) as pool:
        res = pool.map(cellB, cells, chunksize=4)
    bad = [r for r in res if not r[0]]
    leaves = sum(r[4] for r in res)
    mdep = max(r[5] for r in res)
    # smallest proven lower bound of k^3 (F - eta), converted to F scale
    mins = sorted(res, key=lambda r: float(r[2]) / float(r[1]) ** 3)[:3]
    fmin = min(res, key=lambda r: r[6])
    print(f"region B: {len(res) - len(bad)}/{len(res)} cells proved, {leaves} leaves, max depth {mdep}")
    for r in mins:
        print(f"   small leaf: k ~ {float(r[3]):.6f}  lower bound of k^3(F-eta) = {float(r[2]):.3e}")
    print(f"   smallest float F at a cell centre: {fmin[6]:.6e} near k = {float(fmin[1]):.4f}")
    if bad:
        for r in bad[:5]:
            print(f"   FAILED cell near k = {float(r[3]):.9f}, bound {float(r[2]):.3e}")
        print("RESULT: NOT PROVED")
    else:
        print(f"RESULT: F(k) > eta = {eta} proved for all k >= 0")
    A6, A12, E1, Es, Ei = energies(c, eta)
    print(f"A6 = {float(A6):.15f}  A12 = {float(A12):.15f}  c^6 = A12/A6 = {float(A12 / A6):.12f}")
    print(f"E(1)        rounded up: {fmt12(up12(E1))}")
    print(f"E*          rounded up: {fmt12(up12(Es))}")
    print(f"E*/(1-eta)  rounded up: {fmt12(up12(Ei))}")
    print(f"time {time.time() - t0:.1f}s")


if __name__ == '__main__':
    main()
