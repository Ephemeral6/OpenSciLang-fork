"""Independent feasibility check for 'can the two stars be bound' (wide-orbit-feasibility).

Model (re-derived, see record): each star has its own parallax p_i (mas), proper motion mu_i
(mas/yr) and standardized G-flux change f_i; sum of the two stars' 3x3 Mahalanobis costs (catalogue
covariance) plus f1^2+f2^2 <= R^2. Positions fixed. Distance D0/p, D0 = 648000000/pi au.
Tangential velocity K mu/p. Mean RV |m| <= V, RV difference free. Then
  v_min^2 = max(0, |Y.e| - 2 S V)^2 + (Y.n)^2,  Y = K (mu2_3d/p2 - mu1_3d/p1),
  e = (l2-l1)/|l2-l1|, n = l1 x l2/|l1 x l2|, S = |l2-l1|/2,
  r^2 = D0^2 [ (p1-p2)^2/(p1 p2)^2 + 4 S^2/(p1 p2) ],
  M = sum 10^P(g_i), g_i = G_i + 5 log10(p_i/100) - 2.5 log10(1 + f_i/F_i)  (Chevalier+ Table 4 best fit).
Bound iff v_min^2 r < 2 lam V0 M.

Exclusion: branch and bound over (p1, p2, phi), phi = flux share of the budget. On a box the
remaining PM budget is rho^2 <= R^2 - qmin - phi_lo and the PM part given p is a conditional
ellipsoid (Schur complement, exact rationals). For any direction a: dist(Y, segment) >=
[a.Y0(p) - rho sqrt(sum_i K^2 (W_i^T a)^T Sc_i (W_i^T a)/p_i^2) - 2SV|a_e|]/|a|.
All bound evaluations use mpmath interval arithmetic (iv) or exact Fractions; floats only choose
directions, split order and candidate points. Witnesses: exact rational cost, interval inequality.
"""
import csv
import heapq
import json
import math
import sys
from fractions import Fraction as Fr

from mpmath import iv

iv.prec = 128

A_AU = 149597870700
K = Fr(A_AU, 31557600 * 1000)              # km/s per (au / Julian yr)
GM = 132712440018 * 10**9                    # m^3 s^-2
V0 = Fr(GM, 10**6 * A_AU)                    # km^2 s^-2 : GM_sun / 1 au
PC = [Fr("3.129"), Fr("-1.5406"), Fr("0.27513"), Fr("-0.021661"), Fr("0.0005991")]
GMIN, GMAX = 6, 13.5
CONTROL = ""

def I(x):
    if isinstance(x, Fr):
        return iv.mpf(x.numerator) / iv.mpf(x.denominator)
    return iv.mpf(x)

def Ir(lo, hi):
    return iv.mpf([I(lo).a, I(hi).b])

IPI = iv.pi
ID0 = I(648000000) / IPI
IK = I(K)
IV0 = I(V0)
ILN10 = iv.log(I(10))
IPC = [I(c) for c in PC]

def Pi(g):  # interval polynomial (Horner)
    s = IPC[4]
    for c in (IPC[3], IPC[2], IPC[1], IPC[0]):
        s = s * g + c
    return s

def Pf(g):
    return 3.129 + g * (-1.5406 + g * (0.27513 + g * (-0.021661 + g * 0.0005991)))

def dPf(g):
    return -1.5406 + g * (2 * 0.27513 + g * (3 * -0.021661 + g * 4 * 0.0005991))

def check_monotone(n=4000):
    """P'(g) < 0 on [6, 13.5], interval-checked on n subintervals."""
    ok = True
    for k in range(n):
        lo = Fr(6) + Fr(15, 2) * k / n
        hi = Fr(6) + Fr(15, 2) * (k + 1) / n
        g = Ir(lo, hi)
        d = I(PC[1]) + g * (I(2 * PC[2]) + g * (I(3 * PC[3]) + g * I(4 * PC[4])))
        if not d.b < 0:
            ok = False
    return ok

class Star:
    def __init__(self, r, k):
        g = lambda c: float(r[c + k])
        self.ra, self.dec = g("ra"), g("dec")
        self.p, self.sp = Fr(g("parallax")), Fr(g("parallax_error"))
        self.mu = (Fr(g("pmra")), Fr(g("pmdec")))
        sa, sd = Fr(g("pmra_error")), Fr(g("pmdec_error"))
        a, d, c = Fr(g("parallax_pmra_corr")), Fr(g("parallax_pmdec_corr")), Fr(g("pmra_pmdec_corr"))
        s = [self.sp, sa, sd]
        cor = [[1, a, d], [a, 1, c], [d, c, 1]]
        self.cov = [[s[i] * s[j] * cor[i][j] for j in range(3)] for i in range(3)]
        self.covinv = inv3(self.cov)
        sp2 = self.sp ** 2
        self.gam = (self.cov[1][0] / sp2, self.cov[2][0] / sp2)
        self.sc = [[self.cov[i][j] - self.cov[i][0] * self.cov[0][j] / sp2 for j in (1, 2)] for i in (1, 2)]
        det = self.sc[0][0] * self.sc[1][1] - self.sc[0][1] ** 2
        assert self.sc[0][0] > 0 and det > 0, "conditional covariance not positive definite"
        self.G, self.F = Fr(g("phot_g_mean_mag")), Fr(g("phot_g_mean_flux_over_error"))
        self.f = dict(p=float(self.p), sp=float(self.sp), mu=(float(self.mu[0]), float(self.mu[1])),
                      gam=(float(self.gam[0]), float(self.gam[1])),
                      sc=[[float(x) for x in row] for row in self.sc], G=float(self.G), F=float(self.F))

    def mmean(self, p):  # conditional mean PM (float)
        f = self.f
        return (f["mu"][0] + f["gam"][0] * (p - f["p"]), f["mu"][1] + f["gam"][1] * (p - f["p"]))

def inv3(m):
    a, b, c = m[0]; d, e, f = m[1]; g, h, i = m[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    assert det > 0
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e],
           [f * g - d * i, a * i - c * g, c * d - a * f],
           [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[adj[r][s] / det for s in range(3)] for r in range(3)]

def vec(ra, dec, mod):
    if mod is iv:
        a, d = I(ra) * IPI / 180, I(dec) * IPI / 180
    else:
        a, d = math.radians(ra), math.radians(dec)
    ca, sa, cd, sd = mod.cos(a), mod.sin(a), mod.cos(d), mod.sin(d)
    return [cd * ca, cd * sa, sd], [-sa, ca, 0 * ca], [-sd * ca, -sd * sa, cd]

def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

def geom(s1, s2, mod):
    sq = iv.sqrt if mod is iv else math.sqrt
    l1, E1, N1 = vec(s1.ra, s1.dec, mod)
    l2, E2, N2 = vec(s2.ra, s2.dec, mod)
    d = [l2[i] - l1[i] for i in range(3)]
    nd = sq(dot(d, d))
    e = [x / nd for x in d]
    cr = cross(l1, l2)
    nc = sq(dot(cr, cr))
    n = [x / nc for x in cr]
    S = nd / 2
    W1 = [[dot(E1, e), dot(N1, e)], [dot(E1, n), dot(N1, n)]]
    W2 = [[dot(E2, e), dot(N2, e)], [dot(E2, n), dot(N2, n)]]
    return S, W1, W2

class Pair:
    def __init__(self, r):
        self.row = int(r["row1"])
        self.bin = r["bin_au"]
        self.s = [Star(r, "1"), Star(r, "2")]
        self.S, self.W = None, None
        S, W1, W2 = geom(self.s[0], self.s[1], iv)
        self.IS, self.IW = S, [W1, W2]
        S, W1, W2 = geom(self.s[0], self.s[1], math)
        self.S, self.Wf = S, [W1, W2]
        # sanity: float S inside the interval
        assert self.IS.a <= S * (1 + 1e-9) and S * (1 - 1e-9) <= self.IS.b

# ---------------- float model (heuristics only) ----------------

def mass_f(st, p, f):
    g = st.f["G"] + 5 * math.log10(p / 100) - 2.5 * math.log10(1 + f / st.f["F"])
    return 10 ** Pf(g), g

def num_parts(P, p1, p2):
    s1, s2 = P.s
    K_ = float(K)
    m1, m2 = s1.mmean(p1), s2.mmean(p2)
    W1, W2 = P.Wf
    Y0 = [K_ * ((W2[j][0] * m2[0] + W2[j][1] * m2[1]) / p2 - (W1[j][0] * m1[0] + W1[j][1] * m1[1]) / p1) for j in (0, 1)]
    return Y0

def qdir(P, p1, p2, a):
    K_ = float(K)
    tot = 0.0
    for i, (st, p, sg) in enumerate(((P.s[0], p1, -1), (P.s[1], p2, 1))):
        W = P.Wf[i]
        c = [sg * K_ * (W[0][k] * a[0] + W[1][k] * a[1]) / p for k in (0, 1)]
        sc = st.f["sc"]
        tot += c[0] * (sc[0][0] * c[0] + sc[0][1] * c[1]) + c[1] * (sc[1][0] * c[0] + sc[1][1] * c[1])
    return tot

def best_dir(P, p1, p2, rho, V):
    Y0 = num_parts(P, p1, p2)
    twoSV = 2 * P.S * V if V is not None else None

    def h(t):
        a = (math.cos(t), math.sin(t))
        if V is None:
            a = (0.0, math.copysign(1.0, a[1]) if a[1] != 0 else 1.0)
            pen = 0.0
        else:
            pen = twoSV * abs(a[0])
        return a[0] * Y0[0] + a[1] * Y0[1] - rho * math.sqrt(max(qdir(P, p1, p2, a), 0.0)) - pen, a

    if V is None:
        c = [h(math.pi / 2), h(-math.pi / 2)]
        return max(c, key=lambda z: z[0])
    n = 96
    vals = [(h(2 * math.pi * k / n)[0], 2 * math.pi * k / n) for k in range(n)]
    _, t0 = max(vals)
    lo, hi = t0 - 2 * math.pi / n, t0 + 2 * math.pi / n
    for _ in range(40):  # golden-section refine
        m1 = hi - 0.618033988749895 * (hi - lo)
        m2 = lo + 0.618033988749895 * (hi - lo)
        if h(m1)[0] > h(m2)[0]:
            hi = m2
        else:
            lo = m1
    return h((lo + hi) / 2)

def qcost(P, p1, p2):
    s1, s2 = P.s
    return ((p1 - s1.f["p"]) / s1.f["sp"]) ** 2 + ((p2 - s2.f["p"]) / s2.f["sp"]) ** 2

def num_F(P, p1, p2, phi, R, lam, V):
    T = R * R - qcost(P, p1, p2)
    if T < 0:
        return None
    phi = min(phi, T)
    rho = math.sqrt(max(T - phi, 0.0))
    hv, a = best_dir(P, p1, p2, rho, V)
    v = max(hv, 0.0)
    S = P.S
    D0 = 648000000 / math.pi
    r = D0 * math.sqrt((p1 - p2) ** 2 / (p1 * p2) ** 2 + 4 * S * S / (p1 * p2))
    fs = flux_split(P, p1, p2, phi)
    M = mass_f(P.s[0], p1, fs[0])[0] + mass_f(P.s[1], p2, fs[1])[0]
    return v * v * r - 2 * lam * float(V0) * M, dict(T=T, phi=phi, rho=rho, a=a, hv=hv, r=r, M=M, fs=fs)

def flux_split(P, p1, p2, phi):
    gr = []
    for st, p in ((P.s[0], p1), (P.s[1], p2)):
        m, g = mass_f(st, p, 0.0)
        gr.append(-2.5 * m * dPf(g) / st.f["F"])
    nrm = math.hypot(*gr)
    rf = math.sqrt(max(phi, 0.0))
    return (rf * gr[0] / nrm, rf * gr[1] / nrm)

def build_point(P, p1, p2, phi, R, V):
    """Candidate point (floats) at given parallaxes and flux share."""
    T = R * R - qcost(P, p1, p2)
    phi = min(phi, T)
    rho = math.sqrt(max(T - phi, 0.0)) * (1 - 1e-9)
    hv, a = best_dir(P, p1, p2, rho, V)
    t = rho
    if hv <= 0:  # ellipse reaches the segment: shrink to touching radius
        lo, hi = 0.0, rho
        for _ in range(50):
            mid = (lo + hi) / 2
            if best_dir(P, p1, p2, mid, V)[0] > 0:
                lo = mid
            else:
                hi = mid
        t = min(rho, hi * (1 + 1e-7))
        hv, a = best_dir(P, p1, p2, lo, V)
    K_ = float(K)
    cs = []
    for i, (st, p, sg) in enumerate(((P.s[0], p1, -1), (P.s[1], p2, 1))):
        W = P.Wf[i]
        cs.append([sg * K_ * (W[0][k] * a[0] + W[1][k] * a[1]) / p for k in (0, 1)])
    q = qdir(P, p1, p2, a)
    mus = []
    for i, (st, p) in enumerate(((P.s[0], p1), (P.s[1], p2))):
        sc = st.f["sc"]
        c = cs[i]
        dl = [-t * (sc[k][0] * c[0] + sc[k][1] * c[1]) / math.sqrt(q) for k in (0, 1)]
        mm = st.mmean(p)
        mus.append((mm[0] + dl[0], mm[1] + dl[1]))
    fs = flux_split(P, p1, p2, phi * (1 - 1e-9))
    return p1, p2, mus[0], mus[1], fs[0], fs[1]

# ---------------- rigorous parts ----------------

def exact_cost(P, pt):
    p1, p2, mu1, mu2, f1, f2 = [x if isinstance(x, tuple) else Fr(x) for x in pt]
    tot = Fr(f1) ** 2 + Fr(f2) ** 2
    for st, p, mu in ((P.s[0], p1, mu1), (P.s[1], p2, mu2)):
        x = [Fr(p) - st.p, Fr(mu[0]) - st.mu[0], Fr(mu[1]) - st.mu[1]]
        ci = st.covinv
        tot += sum(x[i] * ci[i][j] * x[j] for i in range(3) for j in range(3))
    return tot

def i_mass(st, p, f):
    g = I(st.G) + 5 * iv.log(p / 100) / ILN10 - I(Fr(5, 2)) * iv.log(1 + f / I(st.F)) / ILN10
    return iv.exp(Pi(g) * ILN10), g

def verify_witness(P, pt, R, lam, V):
    """Return (ok, info). pt floats; exact cost <= R^2 and interval-strict inequality."""
    p1, p2, mu1, mu2, f1, f2 = pt
    cost = exact_cost(P, pt)
    if cost > R * R:
        return False, "cost"
    ip = [I(Fr(p1)), I(Fr(p2))]
    imu = [(I(Fr(mu1[0])), I(Fr(mu1[1]))), (I(Fr(mu2[0])), I(Fr(mu2[1])))]
    W = P.IW
    Y = [IK * ((W[1][j][0] * imu[1][0] + W[1][j][1] * imu[1][1]) / ip[1]
               - (W[0][j][0] * imu[0][0] + W[0][j][1] * imu[0][1]) / ip[0]) for j in (0, 1)]
    if V is None:
        ue = I(0)
    else:
        u = abs(Y[0]) - 2 * P.IS * I(V)
        if u.b <= 0:
            ue = I(0)
        elif u.a >= 0:
            ue = u
        else:
            ue = iv.mpf([0, u.b])
    v2 = ue * ue + Y[1] * Y[1]
    pr = ip[0] * ip[1]
    r = ID0 * iv.sqrt((ip[0] - ip[1]) ** 2 / pr ** 2 + 4 * P.IS ** 2 / pr)
    m1, g1 = i_mass(P.s[0], ip[0], I(Fr(f1)))
    m2, g2 = i_mass(P.s[1], ip[1], I(Fr(f2)))
    for g in (g1, g2):
        if not (g.a >= GMIN and g.b <= GMAX):
            return False, "domain"
    lhs = v2 * r
    rhs = 2 * I(Fr(lam)) * IV0 * (m1 + m2)
    ok = lhs.b < rhs.a
    L = float((lhs / (2 * IV0 * (m1 + m2))).mid)
    return ok, dict(L=L, r=float(r.mid), cost=float(cost))

def try_witness(P, p1, p2, R, lam, V):
    best = None
    T = R * R - qcost(P, p1, p2)
    if T < 0:
        return None
    for frac in (0.0, 0.002, 0.02, 0.1, 0.3):
        res = num_F(P, p1, p2, frac * T, R, lam, V)
        if res is None:
            continue
        if best is None or res[0] < best[0]:
            best = (res[0], frac * T)
    if best is None or best[0] >= 0:
        return None
    pt = build_point(P, p1, p2, best[1], R, V)
    ok, info = verify_witness(P, pt, R, lam, V)
    if ok:
        return pt, info
    return None

def box_exclude(P, box, a, R, lam, V):
    """Return reason string if the whole box is rigorously infeasible, else None."""
    p1lo, p1hi, p2lo, p2hi, flo, fhi = box
    s1, s2 = P.s
    R2 = Fr(R) ** 2
    q = Fr(0)
    for st, lo, hi in ((s1, p1lo, p1hi), (s2, p2lo, p2hi)):
        if st.p < lo:
            q += ((lo - st.p) / st.sp) ** 2
        elif st.p > hi:
            q += ((st.p - hi) / st.sp) ** 2
    T = R2 - q
    if T < 0 or flo > T:
        return "budget"
    rho2 = T - flo
    rf2 = min(fhi, T)
    irf = iv.sqrt(I(rf2))
    Mub = I(0)       # bound 1: each star brightened by the full flux budget
    M0 = I(0)        # bound 2: m_i(p_lo, 0) + rho_f * |(L_1, L_2)|, L_i = sup dm_i/df on [0, rho_f]
    LL = I(0)
    frng = iv.mpf([0, irf.b])
    for st, lo in ((s1, p1lo), (s2, p2lo)):
        m, g = i_mass(st, I(lo), irf)
        if g.a < GMIN:
            raise RuntimeError("calibration domain left (bright side)")
        Mub = Mub + iv.mpf(m.b)
        m0, _ = i_mass(st, I(lo), I(0))
        M0 = M0 + iv.mpf(m0.b)
        mr, gr = i_mass(st, I(lo), frng)
        dP = I(PC[1]) + gr * (I(2 * PC[2]) + gr * (I(3 * PC[3]) + gr * I(4 * PC[4])))
        L = (-I(Fr(5, 2)) * mr * dP / (I(st.F) + frng)).b
        LL = LL + iv.mpf(L) ** 2
    Mub2 = M0 + irf * iv.sqrt(LL)
    if Mub2.b < Mub.b:
        Mub = iv.mpf(Mub2.b)
    dlo = max(Fr(0), p1lo - p2hi, p2lo - p1hi)
    pih = p1hi * p2hi
    r_lb = (ID0 * iv.sqrt(I(dlo * dlo / (pih * pih)) + 4 * P.IS ** 2 / I(pih))).a
    rhs = (2 * I(Fr(lam)) * IV0 * Mub).b
    ia = (I(a[0]), I(a[1]))
    aY = I(0)
    qq = I(0)
    for i, (st, lo, hi, sg) in enumerate(((s1, p1lo, p1hi, -1), (s2, p2lo, p2hi, 1))):
        W = P.IW[i]
        wa = [W[0][k] * ia[0] + W[1][k] * ia[1] for k in (0, 1)]
        alpha = IK * (wa[0] * I(st.mu[0] - st.gam[0] * st.p) + wa[1] * I(st.mu[1] - st.gam[1] * st.p))
        beta = IK * (wa[0] * I(st.gam[0]) + wa[1] * I(st.gam[1]))
        term = alpha / Ir(lo, hi) + beta
        aY = aY + sg * term
        sc = st.sc
        qi = wa[0] * (I(sc[0][0]) * wa[0] + I(sc[0][1]) * wa[1]) + wa[1] * (I(sc[1][0]) * wa[0] + I(sc[1][1]) * wa[1])
        qq = qq + IK ** 2 * qi / I(lo) ** 2
    if CONTROL == "broken":   # negative control: drop the proper-motion freedom term (unsound)
        num = aY
    else:
        num = aY - iv.sqrt(I(rho2) * iv.mpf([0, qq.b]))
    if V is not None:
        num = num - 2 * P.IS * I(V) * abs(ia[0])
    if not num.a > 0:
        return None
    vl = (iv.mpf(num.a) / iv.sqrt(ia[0] ** 2 + ia[1] ** 2)).a
    if vl * vl * r_lb >= rhs:
        return "escape"
    return None

def solve(P, R, lam, V, node_limit=20000, witnesses=True, dmax=None):
    s1, s2 = P.s
    R2 = Fr(R) ** 2
    root = (s1.p - R * s1.sp, s1.p + R * s1.sp, s2.p - R * s2.sp, s2.p + R * s2.sp, Fr(0), R2)
    # calibration-domain check over the whole region (faint side)
    for st in (s1, s2):
        _, g = i_mass(st, I(st.p + R * st.sp), -I(Fr(R)))
        if g.b > GMAX:
            raise RuntimeError("calibration domain left (faint side)")
    if witnesses:
        w1, w2 = 1 / s1.f["sp"] ** 2, 1 / s2.f["sp"] ** 2
        p0 = (w1 * s1.f["p"] + w2 * s2.f["p"]) / (w1 + w2)
        for (a, b) in ((p0, p0), (s1.f["p"], s2.f["p"])):
            w = try_witness(P, a, b, R, lam, V)
            if w:
                return "W", w, 0
    heap = [(0.0, 0, root)]
    cnt = 1
    nodes = 0
    while heap:
        _, _, box = heapq.heappop(heap)
        nodes += 1
        if nodes > node_limit:
            top = [box] + [b for _, _, b in heapq.nsmallest(3, heap)]
            print("UNDECIDED", P.row, len(heap), [[float(x) for x in b] for b in top], flush=True)
            return "U", None, nodes
        p1lo, p1hi, p2lo, p2hi, flo, fhi = box
        c1, c2 = float((p1lo + p1hi) / 2), float((p2lo + p2hi) / 2)
        cf = float((flo + fhi) / 2)
        Tc = R * R - qcost(P, c1, c2)
        # directions: optimum at centre for the box's PM budget, plus the centre-to-segment direction
        rho = math.sqrt(max(float(R2) - qcost(P, c1, c2) - float(flo), 0.0))
        cand = [best_dir(P, c1, c2, rho, V)[1], best_dir(P, c1, c2, 0.0, V)[1]]
        if CONTROL == "rot":      # negative control: rotate the separating directions by 90 deg
            cand = [(-b, a_) for (a_, b) in cand]
        why = None
        for a in cand:
            why = box_exclude(P, box, a, R, lam, V)
            if why:
                break
        if why:
            continue
        if witnesses and Tc >= 0:
            w = try_witness(P, c1, c2, R, lam, V)
            if w:
                return "W", w, nodes
        # split: largest normalized width
        w1 = float(p1hi - p1lo) / s1.f["sp"]
        w2 = float(p2hi - p2lo) / s2.f["sp"]
        wf = float(fhi - flo) / R
        k = max(range(3), key=lambda j: (w1, w2, wf)[j])
        lo, hi = box[2 * k], box[2 * k + 1]
        mid = (lo + hi) / 2
        for part in ((lo, mid), (mid, hi)):
            nb = list(box)
            nb[2 * k], nb[2 * k + 1] = part
            nb = tuple(nb)
            pr = 0.0
            if witnesses:
                cc = num_F(P, float((nb[0] + nb[1]) / 2), float((nb[2] + nb[3]) / 2), float((nb[4] + nb[5]) / 2), R, lam, V)
                pr = cc[0] if cc else 1e300
            heapq.heappush(heap, (pr, cnt, nb))
            cnt += 1
    return "N", None, nodes

def load(path):
    return [Pair(r) for r in csv.DictReader(open(path, newline=""))]

def run_one(args):
    row, R, lam, V, limit, wit = args
    P = Pair(row)
    try:
        st, w, nodes = solve(P, R, lam, V, limit, wit)
    except Exception as ex:  # report, never count as exclusion
        import traceback
        return dict(row=P.row, status="E", err=traceback.format_exc()[-600:])
    out = dict(row=P.row, bin=P.bin, status=st, nodes=nodes)
    if w:
        pt, info = w
        out["L"] = info["L"]; out["r"] = info["r"]
        out["pt"] = [pt[0].hex(), pt[1].hex(), pt[2][0].hex(), pt[2][1].hex(), pt[3][0].hex(), pt[3][1].hex(), pt[4].hex(), pt[5].hex()]
    return out

if __name__ == "__main__":
    import argparse
    from multiprocessing import Pool
    ap = argparse.ArgumentParser()
    ap.add_argument("sample"); ap.add_argument("out")
    ap.add_argument("--R", type=float, default=5); ap.add_argument("--lam", default="1.1")
    ap.add_argument("--V", default="50"); ap.add_argument("--limit", type=int, default=20000)
    ap.add_argument("--rows", default=""); ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--nowit", action="store_true")
    ap.add_argument("--control", default="")
    a = ap.parse_args()
    CONTROL = a.control
    R = int(a.R) if a.R == int(a.R) else Fr(a.R)
    lam = Fr(a.lam)
    V = None if a.V == "inf" else Fr(a.V)
    print("P' < 0 on [6,13.5]:", check_monotone(), flush=True)
    pairs = list(csv.DictReader(open(a.sample, newline="")))
    if a.rows:
        keep = set(int(x) for x in a.rows.split(","))
        pairs = [p for p in pairs if int(p["row1"]) in keep]
    jobs = [(P, R, lam, V, a.limit, not a.nowit) for P in pairs]
    with Pool(a.procs) as pool:
        res = pool.map(run_one, jobs, chunksize=4)
    from collections import Counter
    print(Counter(r["status"] for r in res))
    with open(a.out, "w") as f:
        json.dump(dict(R=str(R), lam=str(lam), V=str(V), results=res), f)
