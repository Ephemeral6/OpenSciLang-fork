"""Certified global lateral growth of the adjacent-layer sum around a hollow site (arb balls).

Claim checked: for a in [ALO,AHI], h in [HLO,HHI] and every lateral offset u in the closed
Voronoi cell T_w of the hollow w (the lattice triangle with centroid w; T_{-w} = -T_w by
inversion), with U(s,h) = sum_{x in a L1} V(sqrt(|x+s|^2+h^2)),
        U(w+u, h) - U(w, h) >= kappa |u|^2.
Write u = a(v1 e1 + v2 e2), q(v) = v1^2+v1 v2+v2^2 = |u|^2/a^2, Z = h/a.  Then
        G(v) := U(w+u,h)-U(w,h) = sum_{k != 0} c_k [cos(th_k + 2 pi (m v1 + n v2)) - cos th_k],
        c_k = (a^-12 F6(K_k,Z) - 2 a^-6 F3(K_k,Z))/A1,  th_k = 2 pi (m+n)/3.
Truncation at ring RC: every N-group is a union of 3-fold orbits, so the linear terms of the
omitted rings cancel and |omitted part| <= tau q(v), tau = sum_{ring>RC} |c_k| K_k^2 / 2.
Sufficient condition, proved box by box:  G_RC(v) >= (kappa a^2 + tau) q(v).
  * on S0 = [-s0,s0]^2: Hess_v G_RC - 2 (kappa a^2 + tau) Qm is positive definite (G_RC(0)=0,
    grad G_RC(0)=0 exactly), Qm = [[1,1/2],[1/2,1]];
  * on boxes covering T minus S0: mean-value lower bound of G_RC minus (kappa a^2+tau) max q > 0.
Window version of lateral.py (record 20261229-105446-gavinnull-4eb3).
Run: python3 latw.py KAPPA NPROC NZ NA ALO AHI HLO HHI   (window ends in hundredths)
"""
import sys
import multiprocessing as mp
from flint import arb
from lj_layers import PI, A1, KH0, F, dF_abs_upper, classes, ring_tail, Q, ival

RC = 8
CL = classes(RC)
KN = {N: KH0 * arb(N).sqrt() for N in CL}
SQ32 = arb(3).sqrt() / 2
TWOPI = 2 * PI
# window (hundredths) from argv[5:9]; default is the 4eb3 window
_W = [int(x) for x in sys.argv[5:9]] if len(sys.argv) >= 9 else [96, 99, 76, 83]
ALO, AHI = Q(_W[0], 100), Q(_W[1], 100)
HLO, HHI = Q(_W[2], 100), Q(_W[3], 100)
AL_F, AH_F, HL_F, HH_F = (x / 100 for x in _W)
S0 = 1.0 / 512  # half-width of the Hessian box in v-coordinates (dyadic)


def coeffs(alo, ahi, zlo, zhi):
    """Coefficient balls c_N (enclosing all a in [alo,ahi], Z in [zlo,zhi]) and tau.
    F_s(K,Z) is decreasing in Z, so [F(zhi), F(zlo)] encloses it; in a we use the mean-value
    form c(a) in c(ac) + c'([alo,ahi]) [-ra, ra] with c' = (-12 a^-13 F6 + 12 a^-7 F3)/A1."""
    aa = ival(alo, ahi)
    ac = (alo + ahi) / 2
    ra = (ahi - alo) / 2
    ks = []
    for N, lst in CL.items():
        f6 = ival(F(6, KN[N], zhi), F(6, KN[N], zlo))
        f3 = ival(F(3, KN[N], zhi), F(3, KN[N], zlo))
        c = (ac ** -12 * f6 - 2 * ac ** -6 * f3) / A1
        dc = (-12 * aa ** -13 * f6 + 12 * aa ** -7 * f3) / A1
        c = c + dc * arb(0, 1) * ra
        terms = []
        for (m, n) in lst:
            th = TWOPI * ((m + n) % 3) / 3
            terms.append((m, n, th, th.cos()))
        ks.append((c, terms))
    Zlo = zlo

    def fr(r):
        Kmin, Kmax = SQ32 * r * KH0, r * KH0
        cb = (alo ** -12 * dF_abs_upper(6, 0, Kmin, Kmax, Zlo)
              + 2 * alo ** -6 * dF_abs_upper(3, 0, Kmin, Kmax, Zlo)) / A1
        return 6 * r * cb * Kmax ** 2 / 2
    tau = ring_tail(RC, fr, 5 + 2 + 1, SQ32 * KH0 * Zlo)
    return ks, tau


def hess_ok(ks, beta):
    # ball evaluation of the Hessian over the box [-S0,S0]^2
    h11 = h12 = h22 = arb(0)
    V1 = arb(0, S0)
    V2 = arb(0, S0)
    for c, terms in ks:
        e11 = e12 = e22 = arb(0)
        for m, n, th, cth in terms:
            w = -TWOPI ** 2 * (th + TWOPI * (m * V1 + n * V2)).cos()
            e11 += w * m * m
            e12 += w * m * n
            e22 += w * n * n
        h11 += c * e11
        h12 += c * e12
        h22 += c * e22
    m11 = h11 - 2 * beta
    m12 = h12 - beta
    m22 = h22 - 2 * beta
    det = m11 * m22 - m12 * m12
    return m11 > 0 and det > 0


def box_lb(ks, beta, b):
    """Lower bound of G_RC - beta*q on box b=(x0,x1,y0,y1); grouping by N keeps O(q) accuracy."""
    x0, x1, y0, y1 = b
    c1, c2 = (x0 + x1) / 2, (y0 + y1) / 2
    r1, r2 = (x1 - x0) / 2, (y1 - y0) / 2
    C1, C2 = arb(c1), arb(c2)
    V1, V2 = arb(c1, r1), arb(c2, r2)
    G = arb(0)
    g1 = arb(0)
    g2 = arb(0)
    for c, terms in ks:
        phi = arb(0)
        p1 = arb(0)
        p2 = arb(0)
        for m, n, th, cth in terms:
            phi += (th + TWOPI * (m * C1 + n * C2)).cos() - cth
            s = -TWOPI * (th + TWOPI * (m * V1 + n * V2)).sin()
            p1 += s * m
            p2 += s * n
        G += c * phi
        g1 += c * p1
        g2 += c * p2
    G += g1 * arb(0, r1) + g2 * arb(0, r2)
    qmax = max(arb(x) ** 2 + arb(x) * arb(y) + arb(y) ** 2 for x in (x0, x1) for y in (y0, y1))
    return (G - beta * qmax).lower()


def in_T(b):
    x0, x1, y0, y1 = b
    return not (x1 < -1 / 3 or y1 < -1 / 3 or x0 + y0 > 1 / 3)


def inside_S0(b):
    x0, x1, y0, y1 = b
    return x0 >= -S0 and x1 <= S0 and y0 >= -S0 and y1 <= S0


def bnb(ks, beta, maxdepth=9, n0=12):
    """Cover T minus S0; returns (ok, boxes_checked, worst_box_margin_scaled)."""
    lo, hi = -1 / 3 - 1e-9, 2 / 3 + 1e-9
    w = (hi - lo) / n0
    stack = [((lo + i * w, lo + (i + 1) * w, lo + j * w, lo + (j + 1) * w), 0)
             for i in range(n0) for j in range(n0)]
    cnt = 0
    while stack:
        b, d = stack.pop()
        if not in_T(b) or inside_S0(b):
            continue
        cnt += 1
        if box_lb(ks, beta, b) > 0:
            continue
        if d >= maxdepth:
            return False, cnt, b
        x0, x1, y0, y1 = b
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        stack += [((x0, xm, y0, ym), d + 1), ((xm, x1, y0, ym), d + 1),
                  ((x0, xm, ym, y1), d + 1), ((xm, x1, ym, y1), d + 1)]
    return True, cnt, None


def check_param_box(args):
    """Prove the claim on a-interval x Z-interval; split adaptively on failure."""
    kap100, alo, ahi, zlo, zhi, depth = args
    kappa = Q(kap100, 100)
    ks, tau = coeffs(arb(alo), arb(ahi), arb(zlo), arb(zhi))
    beta = kappa * arb(ahi) ** 2 + tau
    ok = hess_ok(ks, beta)
    nb = 0
    if ok:
        ok, nb, bad = bnb(ks, beta)
    if ok:
        return [(alo, ahi, zlo, zhi, nb, float(tau.upper()))]
    if depth >= 6:
        raise RuntimeError('FAILED on a=[%r,%r] Z=[%r,%r]' % (alo, ahi, zlo, zhi))
    am, zm = (alo + ahi) / 2, (zlo + zhi) / 2
    out = []
    for (a0, a1) in ((alo, am), (am, ahi)):
        for (z0, z1) in ((zlo, zm), (zm, zhi)):
            if a1 * z1 < HL_F - 1e-9 or a0 * z0 > HH_F + 1e-9:   # box outside the window h = aZ
                continue
            out += check_param_box((kap100, a0, a1, z0, z1, depth + 1))
    return out


if __name__ == '__main__':
    kap100 = int(round(float(sys.argv[1]) * 100)) if len(sys.argv) > 1 else 340
    kappa = Q(kap100, 100)
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    nz = int(sys.argv[3]) if len(sys.argv) > 3 else 48
    na = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    # cover a in [AL,AH], Z in [HL/AH, HH/AL] (superset in Z is clipped by h=aZ)
    zmin, zmax = HL_F / AH_F - 1e-12, HH_F / AL_F + 1e-12
    jobs = []
    for i in range(nz):
        z0 = zmin + (zmax - zmin) * i / nz
        z1 = zmin + (zmax - zmin) * (i + 1) / nz
        for j in range(na):
            a0 = AL_F - 1e-12 + (AH_F - AL_F + 2e-12) * j / na
            a1 = AL_F - 1e-12 + (AH_F - AL_F + 2e-12) * (j + 1) / na
            if a1 * z1 < HL_F - 1e-9 or a0 * z0 > HH_F + 1e-9:
                continue
            jobs.append((kap100, a0, a1, z0, z1, 0))
    with mp.Pool(nproc) as pool:
        res = pool.map(check_param_box, jobs, chunksize=1)
    leaves = [x for r in res for x in r]
    print('kappa =', kappa, ' parameter boxes proved:', len(leaves),
          ' v-boxes checked:', sum(x[4] for x in leaves), ' max tau:', max(x[5] for x in leaves))
    print('PROVED: U(w+u,h)-U(w,h) >= kappa |u|^2 on T_w for all a in [%s,%s], h in [%s,%s]' % (AL_F, AH_F, HL_F, HH_F))
