"""Second-order interval bound for E(lam, p) = energy per atom of the stacking p scaled by lam.

Coordinates: x = (lam, p), p as in cert.py (in-plane spacing 1 before scaling).  Per term
psi = phi(s)/2, s = lam^2 Q(p), phi(s) = s^-6 - 2 s^-3, Q = x^2 + x y + y^2 + z^2 (oblique coordinates).
E = (1/3) sum over ordered pairs of psi; E* (best scale) = min over lam of E.
The terms omitted from the finite sums are bounded through eps6 / eps12 of cert.py:
E >= Etrunc - lam^-6 eps6 - lam^-12 eps12 / 2.
"""
import numpy as np, math
from cert import (dn, up, iadd, imul, iscale, isq, irecip_pos, ipm, isum, iseg, gam, int_grid, layers,
                  fourier_corr, tail2d, SELF6, SELF12, PI_S3, GM, lam_min_lower)

S1 = (7.0 / 4.0) ** (1 / 3)          # argmax of phi'
S2 = 2.8 ** (1 / 3)                  # argmin of phi''
DPHI_MAX = 72.0 / 49.0 / (S1 * (1 - 1e-12)) * (1 + 1e-12)        # phi'(S1) = (72/49)/S1
DDPHI_MIN = -9.0 / (S2 * (1 - 1e-12)) ** 5 * (1 + 1e-12)          # phi''(S2) = -9 S2^-5
S1I = (S1 * (1 - 1e-12), S1 * (1 + 1e-12)); S2I = (S2 * (1 - 1e-12), S2 * (1 + 1e-12))

def pows(s):  # s interval (positive) -> enclosures of s^-k
    r = irecip_pos(s)
    r2 = ipm(r, r); r3 = ipm(r2, r); r4 = ipm(r2, r2); r5 = ipm(r4, r)
    r6 = ipm(r3, r3); r7 = ipm(r6, r); r8 = ipm(r4, r4)
    return r3, r4, r5, r6, r7, r8
def isubm(a, b): return dn(a[0] - b[1]), up(a[1] - b[0])

def phis(s):
    """enclosures of phi, phi', phi'' over the intervals s (arrays), using the unimodal shapes:
    phi: valley (min -1 at s=1); phi': peak at S1; phi'': valley at S2."""
    lo, hi = s
    out = []
    P = [pows((lo, lo)), pows((hi, hi))]
    def f0(r): r3, r4, r5, r6, r7, r8 = r; return isubm(r6, iscale(2.0, r3))
    def f1(r): r3, r4, r5, r6, r7, r8 = r; return isubm(iscale(6.0, r4), iscale(6.0, r7))
    def f2(r): r3, r4, r5, r6, r7, r8 = r; return isubm(iscale(42.0, r8), iscale(24.0, r5))
    for f, kind, ext, val in ((f0, "valley", (1.0, 1.0), -1.0), (f1, "peak", S1I, DPHI_MAX), (f2, "valley", S2I, DDPHI_MIN)):
        a = f(P[0]); b = f(P[1])
        inside = (lo <= ext[1]) & (hi >= ext[0])
        if kind == "valley":
            l = np.where(inside, val, np.minimum(a[0], b[0])); h = np.maximum(a[1], b[1])
        else:
            l = np.minimum(a[0], b[0]); h = np.where(inside, val, np.maximum(a[1], b[1]))
        out.append((l, h))
    return out

def lampow(L, k):  # interval lam^k (k may be negative), L positive interval
    if k < 0:
        L = irecip_pos(L); k = -k
    r = (np.float64(1.0), np.float64(1.0))
    for _ in range(k):
        r = ipm(r, L)
    return r

class Setup:
    def __init__(s, P=16.0, Z0=2.0, ZMAX=100.0, ZF=10.0):
        s.P, s.Z0, s.ZMAX, s.ZF = P, Z0, ZMAX, ZF
        s.t6 = tail2d(P, 6); s.t12 = tail2d(P, 12)
        s.fcF = [float(x[0]) for x in fourier_corr(np.array([ZF]))]   # Fourier bound for every layer with |z| >= ZF
        int_grid(P + 10)

def kron_mu(mu, v):  # mu (n,3) exact, v interval (n,3) -> (n,9) at index 3k+a
    return iscale(np.repeat(mu, 3, axis=1), (np.tile(v[0], 3), np.tile(v[1], 3)))

def evaluate(st, pc, hw, lc, lr, point=False, prad=1.0):
    pc = np.asarray(pc, float); hw = np.asarray(hw, float)
    F = pc.reshape(3, 3); Hh = hw.reshape(3, 3)
    mus, zc, zr, near, far, cz_lo = layers(st, pc, hw)
    rad = 0.0 if point else prad
    L = (np.float64(dn(lc - lr)), np.float64(up(lc + lr)))
    if point: L = (np.float64(lc), np.float64(lc))
    vals = []; grads = []; hess = []   # interval pieces, (10,) and (10,10)
    U1 = []; W1 = []                    # A6, A12 at lam = 1 (for the optimal-scale interval)
    def addg(gl, gp, Hll, Hlp, Hpp):    # gp (9,), Hlp (9,), Hpp (9,9) intervals
        g = (np.concatenate([[gl[0]], gp[0]]), np.concatenate([[gl[1]], gp[1]]))
        Hlo = np.zeros((10, 10)); Hhi = np.zeros((10, 10))
        Hlo[0, 0], Hhi[0, 0] = Hll
        Hlo[0, 1:], Hhi[0, 1:] = Hlp; Hlo[1:, 0], Hhi[1:, 0] = Hlp
        Hlo[1:, 1:], Hhi[1:, 1:] = Hpp
        grads.append(g); hess.append((Hlo, Hhi))
    z9 = (np.zeros(9), np.zeros(9)); z99 = (np.zeros((9, 9)), np.zeros((9, 9)))
    eps6 = eps12 = eps6lo = eps12up = 0.0
    # remainder |z| > ZMAX (mean field + Fourier <= 2 mean field), per pair, both sides
    rem = 2 * (st.ZMAX ** -4 + st.ZMAX ** -3 / (3 * cz_lo))
    eps6 += 9 * 2 * PI_S3[1] * rem * (1 + 1e-9)          # (9 ordered pairs; divided by 3 at the end)
    # ---- self layer: 3 atoms x (1/2)(lam^-12 S12 - 2 lam^-6 S6) ----
    S6 = (np.float64(3 * SELF6[0]), np.float64(3 * SELF6[1])); S12 = (np.float64(3 * SELF12[0]), np.float64(3 * SELF12[1]))
    l6, l7, l8, l12, l13, l14 = (lampow(L, k) for k in (-6, -7, -8, -12, -13, -14))
    vals.append(isubm(iscale(0.5, ipm(l12, S12)), ipm(l6, S6)))
    addg(isubm(iscale(6.0, ipm(l7, S6)), iscale(6.0, ipm(l13, S12))), z9,
         isubm(iscale(78.0, ipm(l14, S12)), iscale(42.0, ipm(l8, S6))), z9, z99)
    U1.append(S6); W1.append(S12)
    # ---- near layers: direct sums ----
    mN = mus[near]; ng = len(mN)
    xc = mN @ F[:, 0]; yc = mN @ F[:, 1]
    xc = xc - np.floor(xc); yc = yc - np.floor(yc)
    rx = np.abs(mN) @ Hh[:, 0]; ry = np.abs(mN) @ Hh[:, 1]
    dlat = up(np.sqrt(rx * rx + rx * ry + ry * ry) * (1 + 1e-12))
    assert dlat.max() < 8
    ag, bg, r2g = int_grid(st.P + 10)
    A = []; B = []; starts = []; gid = []; pos = 0
    for g in range(ng):
        R = st.P + dlat[g] + 1.75
        k = np.searchsorted(r2g, R * R, side="right")
        a = ag[:k] + xc[g]; b = bg[:k] + yc[g]
        keep = (a * a + a * b + b * b) <= (st.P + dlat[g]) ** 2 * (1 + 1e-12) + 1e-12
        a = a[keep]; b = b[keep]
        starts.append(pos); pos += len(a); A.append(a); B.append(b); gid.append(np.full(len(a), g))
    a = np.concatenate(A); b = np.concatenate(B); gid = np.concatenate(gid); starts = np.array(starts)
    nmax = int(np.max(np.diff(np.append(starts, pos))))
    ur = rad * (rx + ry / 2)[gid]; vr = rad * ry[gid]; w2r = rad * (rx / 2 + ry)[gid]
    zcg = zc[near][gid]; zrg = rad * zr[near][gid]
    uc = a + b / 2; w2c = a / 2 + b
    uI = (dn(uc - ur), up(uc + ur)); vI = (dn(b - vr), up(b + vr))
    zI = (dn(zcg - zrg), up(zcg + zrg)); w2I = (dn(w2c - w2r), up(w2c + w2r))
    Q = iadd(iadd(isq(uI), iscale(0.75, isq(vI))), isq(zI))
    if True:
        rQ = pows(Q)
        U1.append(isum(rQ[0])); W1.append(isum(rQ[3]))
    L2 = ipm(L, L)
    s = ipm(Q, (np.full(len(a), L2[0]), np.full(len(a), L2[1])))
    ph, dph, ddph = phis(s)
    vals.append(iscale(0.5, isum(ph)))
    wv = [uI, w2I, zI]
    seg = lambda x: iseg(x, starts, nmax)
    A1 = seg(imul(dph, Q)); A0 = seg(dph)
    Av = [seg(imul(dph, w)) for w in wv]
    dQ = imul(ddph, Q)
    B2 = seg(imul(dQ, Q)); Bv = [seg(imul(dQ, w)) for w in wv]
    Bm = {}
    for x in range(3):
        for y in range(x, 3):
            Bm[x, y] = Bm[y, x] = seg(imul(ddph, imul(wv[x], wv[y])))
    stack3 = lambda lst: (np.stack([t[0] for t in lst], 1), np.stack([t[1] for t in lst], 1))
    Avs = stack3(Av); Bvs = stack3(Bv)
    Bmat = (np.stack([np.stack([Bm[x, y][0] for y in range(3)], -1) for x in range(3)], -2),
            np.stack([np.stack([Bm[x, y][1] for y in range(3)], -1) for x in range(3)], -2))
    l1 = L; l3 = lampow(L, 3); l4 = ipm(L2, L2)
    bc = lambda I, n: (I[0][..., None] if n == 1 else I[0], I[1][..., None] if n == 1 else I[1])
    # gradient
    gl = isum(ipm(l1, A1) if False else imul(l1, A1))
    gp = isum(imul(L2, kron_mu(mN, Avs)))
    Hll = isum(iadd(iscale(2.0, imul(L2, B2)), A1))
    Hlp = isum(iadd(iscale(2.0, imul(l3, kron_mu(mN, Bvs))), iscale(2.0, imul(l1, kron_mu(mN, Avs)))))
    mm = mN[:, :, None] * mN[:, None, :]
    KH = np.repeat(np.repeat(mm, 3, axis=1), 3, axis=2)
    BmT = (np.tile(Bmat[0], (1, 3, 3)), np.tile(Bmat[1], (1, 3, 3)))
    GmT = np.tile(GM, (3, 3))[None]
    A0G = imul((A0[0][:, None, None], A0[1][:, None, None]), (GmT, GmT))
    Hpp = isum(iadd(iscale(2.0, imul(l4, iscale(KH, BmT))), imul(L2, iscale(KH, A0G))))
    addg(gl, gp, Hll, Hlp, Hpp)
    eps6 += ng * st.t6; eps12up += ng * st.t12
    # ---- far layers: mean field ----
    mF = mus[far]
    zcf = zc[far]; zrf = rad * zr[far]; sgn = np.sign(zcf)
    za = (dn(np.abs(zcf) - zrf), up(np.abs(zcf) + zrf))
    rz = irecip_pos(za)
    z2 = ipm(rz, rz); z4 = ipm(z2, z2); z5 = ipm(z4, rz); z6 = ipm(z4, z2)
    z8 = ipm(z4, z4); z10 = ipm(z8, z2); z11 = ipm(z10, rz); z12 = ipm(z6, z6)
    n = len(zcf)
    c6 = (np.full(n, PI_S3[0]), np.full(n, PI_S3[1])); c12 = (dn(c6[0] * 0.4), up(c6[1] * 0.4))
    F6 = ipm(c6, z4); F12 = ipm(c12, z10)
    F6d = iscale(-4.0, ipm(c6, z5)); F6dd = iscale(20.0, ipm(c6, z6))
    F12d = iscale(-10.0, ipm(c12, z11)); F12dd = iscale(110.0, ipm(c12, z12))
    if True:
        U1.append(isum(F6)); W1.append(isum(F12))
    vals.append(isum(isubm(iscale(0.5, imul(l12, F12)), imul(l6, F6))))
    gl = isum(isubm(iscale(6.0, imul(l7, F6)), iscale(6.0, imul(l13, F12))))
    t = isubm(iscale(0.5, imul(l12, F12d)), imul(l6, F6d))
    Kg = np.zeros((n, 9)); Kg[:, 2::3] = sgn[:, None] * mF
    gp = isum(iscale(Kg, (t[0][:, None], t[1][:, None])))
    Hll = isum(isubm(iscale(78.0, imul(l14, F12)), iscale(42.0, imul(l8, F6))))
    t = isubm(iscale(6.0, imul(l7, F6d)), iscale(6.0, imul(l13, F12d)))
    Hlp = isum(iscale(Kg, (t[0][:, None], t[1][:, None])))
    t = isubm(iscale(0.5, imul(l12, F12dd)), imul(l6, F6dd))
    KH = np.zeros((n, 9, 9)); KH[:, 2::3, 2::3] = mF[:, :, None] * mF[:, None, :]
    Hpp = isum(iscale(KH, (t[0][:, None, None], t[1][:, None, None])))
    addg(gl, gp, Hll, Hlp, Hpp)
    zl = np.maximum(dn(np.abs(zcf) - zr[far]), st.Z0)
    closeF = zl < st.ZF
    f6, f12 = fourier_corr(zl[closeF])
    nf = int(np.sum(~closeF))
    e6f = float(np.sum(f6)) + nf * st.fcF[0]; e12f = float(np.sum(f12)) + nf * st.fcF[1]
    eps6 += e6f; eps6lo += e6f; eps12 += e12f; eps12up += e12f
    # ---- totals (per atom: divide by 3) ----
    def tot(parts):
        return isum((np.stack([p[0] for p in parts]), np.stack([p[1] for p in parts])))
    third = lambda x: (dn(x[0] / 3), up(x[1] / 3))
    out = dict(E=third(tot(vals)), g=third(tot(grads)), H=third(tot(hess)), nnear=ng,
               eps6=float(up(eps6 / 3 * (1 + 1e-12))), eps12=float(up(eps12 / 3 * (1 + 1e-12))),
               eps6lo=float(up(eps6lo / 3 * (1 + 1e-12))), eps12up=float(up(eps12up / 3 * (1 + 1e-12))))
    if True:
        out["A6"] = third(tot(U1)); out["A12"] = third(tot(W1))
    return out

def lam_star(st, pc, hw):
    """interval containing the optimal scale lam*(p) = (A12/A6)^(1/6) for all p in the box"""
    b = evaluate(st, pc, hw, 1.0, 0.0)
    a6lo = b["A6"][0] - b["eps6lo"]; a6hi = b["A6"][1] + b["eps6"]
    a12lo = b["A12"][0] - b["eps12"]; a12hi = b["A12"][1] + b["eps12up"]
    lo = (a12lo / a6hi) ** (1 / 6) * (1 - 1e-12); hi = (a12hi / a6lo) ** (1 / 6) * (1 + 1e-12)
    return lo, hi, b

def box_lower(st, pc, hw, lc, lr):
    """rigorous lower bound of E(lam, p) over |lam - lc| <= lr, |p - pc| <= hw."""
    pc = np.asarray(pc, float); hw = np.asarray(hw, float)
    cen = evaluate(st, pc, hw, lc, lr, point=True)
    box = evaluate(st, pc, hw, lc, lr)
    Llo = lc - lr
    corr = float(up(box["eps6"] * Llo ** -6 * (1 + 1e-12) + 0.5 * box["eps12"] * Llo ** -12 * (1 + 1e-12)))
    lb0 = float(dn(box["E"][0] - corr))
    g = cen["g"]; H = box["H"]
    gm = (g[0] + g[1]) / 2; gr = up(np.maximum(g[1] - gm, gm - g[0]))
    Hm = (H[0] + H[1]) / 2; Hr = up(np.maximum(H[1] - Hm, Hm - H[0]))
    Hm = (Hm + Hm.T) / 2; Hr = up(np.maximum(Hr, Hr.T) * (1 + 1e-12))
    D = np.concatenate([[lr], hw])
    Hy = Hm * D[:, None] * D[None, :]
    mu = lam_min_lower(Hy)
    gy = gm * D
    if mu > 0:
        t = np.where(np.abs(gy) <= mu, -gy * gy / (2 * mu), -np.abs(gy) + mu / 2)
    else:
        t = -np.abs(gy) + mu / 2
    quad = float(np.sum(t)) - 1e-12 * (float(np.sum(np.abs(gy))) + abs(mu) * 10) - 1e-300
    lin_r = float(np.sum(gr * D)); quad_r = 0.5 * float(D @ Hr @ D)
    Ec = float(cen["E"][0])
    lb2 = Ec - corr + quad - (lin_r + quad_r) * (1 + 1e-12) - 1e-12 * (abs(Ec) + corr)
    return max(lb0, lb2), dict(lb0=lb0, lb2=lb2, mu=mu, Ec=(Ec - corr, float(cen["E"][1])), nnear=box["nnear"],
                               quad=quad, lin_r=lin_r, quad_r=quad_r)
