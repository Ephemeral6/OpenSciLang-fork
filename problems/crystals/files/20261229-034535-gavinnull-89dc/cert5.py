"""Rigorous lower bounds for the best-scale energy of 3-layer stackings of triangular lattices,
over boxes of a linear parametrisation q (n coordinates).

Geometry (in-plane spacing 1 before scaling; oblique lateral coordinates, e1 = (1,0), e2 = (1/2, sqrt3/2)):
step k = (f_k, h_k) = c_k + B_k q  (B_k: 3 x n, exact small integers; c_k exact dyadic).
Atoms X_0 = 0, X_1 = step1, X_2 = step1 + step2; period c = step1 + step2 + step3; lattice T + Z c.
Layer (i, j, m): v = sum_k mu_k step_k + (n1, n2, 0), mu_k = m + [k<=j] - [k<=i], i.e. v = v0 + A q + n
with A = sum_k mu_k B_k.  Q = x^2 + x y + y^2 + z^2.  E(lam, q) = (1/3) sum over ordered pairs of
phi(lam^2 Q)/2, phi(s) = s^-6 - 2 s^-3.  E*(q) = min over lam = -A6^2 / (2 A12).

Bound on a box (q in qc +- hw), all in outward-rounded interval arithmetic:
  * finite sums U ~ A6, W ~ A12 at lam = 1 over a term set fixed by the box (self layer; layers with
    |z| < Z0: all in-plane points with lateral distance <= P; layers Z0 <= |z| <= ZMAX: exact mean field);
    eps6 (>= omitted part of A6: in-plane tails beyond P, Poisson corrections of the mean field, |z| > ZMAX),
    eps12 (>= |Poisson corrections| of A12; the other omitted A12 terms are >= 0).
  * Et(lam, q) = lam^-12 (W - eps12)/2 - lam^-6 (U + eps6) <= E;  G(q) = min_lam Et <= E*(q).
  * lam~(q) = ((W - eps12)/(U + eps6))^(1/6); its range over the box by the mean-value theorem.
  * second-order Taylor bound of Et over (lam range) x box with an interval Hessian, minimised over the box.
"""
import numpy as np, math
from cert import (dn, up, iadd, imul, iscale, isq, irecip_pos, ipm, isum, iseg, int_grid, fourier_corr,
                  tail2d, SELF6, SELF12, PI_S3, GM, lam_min_lower)
from cert2 import phis, pows, lampow, isubm

class Param:
    """p-steps: list of (c_k (3,), B_k (3,n)) for k = 1,2,3"""
    def __init__(s, steps):
        s.c = [np.asarray(c, float) for c, B in steps]
        s.B = [np.asarray(B, float) for c, B in steps]
        s.n = s.B[0].shape[1]

class Setup:
    def __init__(s, P=16.0, Z0=2.0, ZMAX=100.0, ZF=10.0):
        s.P, s.Z0, s.ZMAX, s.ZF = P, Z0, ZMAX, ZF
        s.t6 = tail2d(P, 6); s.t12 = tail2d(P, 12)
        s.fcF = [float(x[0]) for x in fourier_corr(np.array([ZF]))]
        int_grid(P + 12)

def layers(st, par, qc, hw):
    steps_c = [par.c[k] + par.B[k] @ qc for k in range(3)]
    steps_r = [np.abs(par.B[k]) @ hw for k in range(3)]
    cz = sum(s[2] for s in steps_c); czr = sum(s[2] for s in steps_r)
    cz_lo = cz - czr; cz_hi = cz + czr
    assert cz_lo > 0
    mmax = int(math.ceil((st.ZMAX + cz_hi) / cz_lo)) + 1
    m = np.arange(-mmax, mmax + 1)
    mus = []
    for i in range(3):
        for j in range(3):
            base = np.array([(k <= j) - (k <= i) for k in (1, 2, 3)], float)
            mu = m[:, None] + base[None, :]
            if i == j:
                mu = mu[m != 0]
            mus.append(mu)
    mus = np.concatenate(mus)
    Bs = np.stack(par.B)                                    # (3, 3, n)
    A = np.einsum("lk,kan->lan", mus, Bs)                   # (L, 3, n)
    v0 = np.einsum("lk,ka->la", mus, np.stack(steps_c))     # centre coordinates (x, y, z)
    zr = np.abs(A[:, 2, :]) @ hw
    zlo = np.abs(v0[:, 2]) - zr
    near = zlo < st.Z0
    far = (~near) & (zlo <= st.ZMAX)
    return A, v0, zr, near, far, cz_lo

def evaluate(st, par, qc, hw, lc, lr, mode):
    """mode 'box': intervals over the box and lam in [lc-lr, lc+lr];
    mode 'cen': at q = qc (term set of the box), lam in [lc-lr, lc+lr].
    Returns E, grad (n+1; index 0 = lam), Hessian (n+1)^2, A6, A12 and grad A6, grad A12 at lam = 1."""
    qc = np.asarray(qc, float); hw = np.asarray(hw, float); n = par.n
    A, v0, zr, near, far, cz_lo = layers(st, par, qc, hw)
    rad = 1.0 if mode == "box" else 0.0
    L = (np.float64(dn(lc - lr)), np.float64(up(lc + lr)))
    N = n + 1
    vals = []; grads = []; hess = []; U1 = []; W1 = []; gU1 = []; gW1 = []
    eps6 = eps12 = eps6lo = eps12up = 0.0
    rem = 2 * (st.ZMAX ** -4 + st.ZMAX ** -3 / (3 * cz_lo))
    eps6 += 9 * 2 * PI_S3[1] * rem * (1 + 1e-9)
    l6, l7, l8, l12, l13, l14 = (lampow(L, k) for k in (-6, -7, -8, -12, -13, -14))
    # self layers (3 atoms)
    S6 = (np.float64(3 * SELF6[0]), np.float64(3 * SELF6[1])); S12 = (np.float64(3 * SELF12[0]), np.float64(3 * SELF12[1]))
    vals.append(isubm(iscale(0.5, ipm(l12, S12)), ipm(l6, S6)))
    g = (np.zeros(N), np.zeros(N)); Hs = (np.zeros((N, N)), np.zeros((N, N)))
    t = isubm(iscale(6.0, ipm(l7, S6)), iscale(6.0, ipm(l13, S12))); g[0][0], g[1][0] = t
    t = isubm(iscale(78.0, ipm(l14, S12)), iscale(42.0, ipm(l8, S6))); Hs[0][0, 0], Hs[1][0, 0] = t
    grads.append(g); hess.append(Hs); U1.append(S6); W1.append(S12)
    # ---- near layers ----
    An = A[near]; vn = v0[near]; ng = len(An)
    xc = vn[:, 0] - np.floor(vn[:, 0]); yc = vn[:, 1] - np.floor(vn[:, 1])
    ry = np.abs(An[:, 1, :]) @ hw; rzn = np.abs(An[:, 2, :]) @ hw
    rU = np.abs(An[:, 0, :] + An[:, 1, :] / 2) @ hw; rW2 = np.abs(An[:, 0, :] / 2 + An[:, 1, :]) @ hw
    dlat = up(np.sqrt(rU * rU + 0.75 * ry * ry) * (1 + 1e-12))
    assert dlat.max() < 10
    ag, bg, r2g = int_grid(st.P + 12)
    XA = []; YB = []; gid = []; starts = []; pos = 0
    for gi in range(ng):
        R = st.P + dlat[gi] + 1.75
        k = np.searchsorted(r2g, R * R, side="right")
        a = ag[:k] + xc[gi]; b = bg[:k] + yc[gi]
        keep = (a * a + a * b + b * b) <= (st.P + dlat[gi]) ** 2 * (1 + 1e-12) + 1e-12
        starts.append(pos); pos += int(keep.sum()); XA.append(a[keep]); YB.append(b[keep])
        gid.append(np.full(int(keep.sum()), gi))
    a = np.concatenate(XA); b = np.concatenate(YB); gid = np.concatenate(gid); starts = np.array(starts)
    nmax = int(np.max(np.diff(np.append(starts, pos))))
    # TINY covers the rounding of the non-dyadic site constants (1/3, 2/3) and of a + xc, a + b/2, ...
    TINY = 2e-14
    ur = rad * up(rU * (1 + 1e-15))[gid] + TINY; vr = rad * ry[gid] + TINY; w2r = rad * up(rW2 * (1 + 1e-15))[gid] + TINY
    zcg = vn[gid, 2]; zrg = rad * rzn[gid] + TINY
    uc = a + b / 2; w2c = a / 2 + b
    uI = (dn(uc - ur), up(uc + ur)); vI = (dn(b - vr), up(b + vr))
    zI = (dn(zcg - zrg), up(zcg + zrg)); w2I = (dn(w2c - w2r), up(w2c + w2r))
    Q = iadd(iadd(isq(uI), iscale(0.75, isq(vI))), isq(zI))
    rQ = pows(Q)                                   # Q^-3 .. Q^-8
    U1.append(isum(rQ[0])); W1.append(isum(rQ[3]))
    L2 = ipm(L, L); l3 = ipm(L2, L); l4 = ipm(L2, L2)
    s = ipm(Q, (np.full(len(a), L2[0]), np.full(len(a), L2[1])))
    ph, dph, ddph = phis(s)
    vals.append(iscale(0.5, isum(ph)))
    wv = [uI, w2I, zI]
    seg = lambda x: iseg(x, starts, nmax)
    st3 = lambda lst: (np.stack([t[0] for t in lst], 1), np.stack([t[1] for t in lst], 1))
    A1 = seg(imul(dph, Q)); A0 = seg(dph)
    Av = st3([seg(imul(dph, w)) for w in wv])
    dQ = imul(ddph, Q)
    B2 = seg(imul(dQ, Q)); Bv = st3([seg(imul(dQ, w)) for w in wv])
    Bm = {}
    for x in range(3):
        for y in range(x, 3):
            Bm[x, y] = Bm[y, x] = seg(imul(ddph, imul(wv[x], wv[y])))
    Bmat = (np.stack([np.stack([Bm[x, y][0] for y in range(3)], -1) for x in range(3)], -2),
            np.stack([np.stack([Bm[x, y][1] for y in range(3)], -1) for x in range(3)], -2))
    # gradients of A6, A12 at lam = 1: d Q^-3 = -3 Q^-4 * 2 A^T w ; d Q^-6 = -6 Q^-7 * 2 A^T w
    def ATv(vec3):
        lo, hi = vec3
        At = np.swapaxes(An, 1, 2)                 # (ng, n, 3)
        p = iscale(At, (lo[:, None, :], hi[:, None, :]))          # (ng, n, 3)
        q3 = isum((p[0], p[1]), axis=2)
        return isum(q3, axis=0)
    def ATMA(M33):  # sum_g A_g^T M_g A_g ; M interval (ng,3,3)
        lo, hi = M33
        out_lo = np.zeros((n, n)); out_hi = np.zeros((n, n))
        for x in range(3):
            for y in range(3):
                c = An[:, x, :, None] * An[:, y, None, :]          # (ng, n, n) exact products
                t = iscale(c, (lo[:, x, y][:, None, None], hi[:, x, y][:, None, None]))
                tt = isum(t, axis=0)
                out_lo, out_hi = iadd((out_lo, out_hi), tt)
        return out_lo, out_hi
    for (power, rpow) in ((3, rQ[1]), (6, rQ[4])):
        coef = -2.0 * power
        sw = st3([seg(imul(iscale(coef, rpow), w)) for w in wv])
        (gU1 if power == 3 else gW1).append(ATv(sw))
    # gradient of Et part: lam: lam A1 ; q: lam^2 A^T Av   (A1 = sum phi' Q, Av = sum phi' w)
    g = (np.zeros(N), np.zeros(N)); Hs = (np.zeros((N, N)), np.zeros((N, N)))
    t = isum(imul(L, A1)); g[0][0], g[1][0] = t
    t = imul(L2, ATv(Av)); g[0][1:], g[1][1:] = t
    t = isum(iadd(iscale(2.0, imul(L2, B2)), A1)); Hs[0][0, 0], Hs[1][0, 0] = t
    t = iadd(iscale(2.0, imul(l3, ATv(Bv))), iscale(2.0, imul(L, ATv(Av))))
    Hs[0][0, 1:], Hs[1][0, 1:] = t; Hs[0][1:, 0], Hs[1][1:, 0] = t
    GmA0 = imul((A0[0][:, None, None], A0[1][:, None, None]), (GM[None], GM[None]))
    t = iadd(iscale(2.0, imul(l4, ATMA(Bmat))), imul(L2, ATMA(GmA0)))
    Hs[0][1:, 1:], Hs[1][1:, 1:] = t
    grads.append(g); hess.append(Hs)
    eps6 += ng * st.t6; eps12up += ng * st.t12
    # ---- far layers: mean field in z = a_z . q + z0 ----
    Af = A[far][:, 2, :]; zcf = v0[far, 2]; zrf = rad * zr[far] + 2e-14; sgn = np.sign(zcf); nfl = len(zcf)
    za = (dn(np.abs(zcf) - zrf), up(np.abs(zcf) + zrf))
    rz = irecip_pos(za)
    z2 = ipm(rz, rz); z4 = ipm(z2, z2); z5 = ipm(z4, rz); z6 = ipm(z4, z2)
    z8 = ipm(z4, z4); z10 = ipm(z8, z2); z11 = ipm(z10, rz); z12 = ipm(z6, z6)
    c6 = (np.full(nfl, PI_S3[0]), np.full(nfl, PI_S3[1])); c12 = (dn(c6[0] * 0.4), up(c6[1] * 0.4))
    F6 = ipm(c6, z4); F12 = ipm(c12, z10)
    F6d = iscale(-4.0, ipm(c6, z5)); F6dd = iscale(20.0, ipm(c6, z6))
    F12d = iscale(-10.0, ipm(c12, z11)); F12dd = iscale(110.0, ipm(c12, z12))
    U1.append(isum(F6)); W1.append(isum(F12))
    K = sgn[:, None] * Af                                           # exact
    gU1.append(isum(iscale(K, (F6d[0][:, None], F6d[1][:, None]))))
    gW1.append(isum(iscale(K, (F12d[0][:, None], F12d[1][:, None]))))
    vals.append(isum(isubm(iscale(0.5, imul(l12, F12)), imul(l6, F6))))
    g = (np.zeros(N), np.zeros(N)); Hs = (np.zeros((N, N)), np.zeros((N, N)))
    t = isum(isubm(iscale(6.0, imul(l7, F6)), iscale(6.0, imul(l13, F12)))); g[0][0], g[1][0] = t
    t = isubm(iscale(0.5, imul(l12, F12d)), imul(l6, F6d))
    t = isum(iscale(K, (t[0][:, None], t[1][:, None]))); g[0][1:], g[1][1:] = t
    t = isum(isubm(iscale(78.0, imul(l14, F12)), iscale(42.0, imul(l8, F6)))); Hs[0][0, 0], Hs[1][0, 0] = t
    t = isubm(iscale(6.0, imul(l7, F6d)), iscale(6.0, imul(l13, F12d)))
    t = isum(iscale(K, (t[0][:, None], t[1][:, None]))); Hs[0][0, 1:], Hs[1][0, 1:] = t; Hs[0][1:, 0], Hs[1][1:, 0] = t
    t = isubm(iscale(0.5, imul(l12, F12dd)), imul(l6, F6dd))
    KK = Af[:, :, None] * Af[:, None, :]
    t = isum(iscale(KK, (t[0][:, None, None], t[1][:, None, None]))); Hs[0][1:, 1:], Hs[1][1:, 1:] = t
    grads.append(g); hess.append(Hs)
    zl = np.maximum(dn(np.abs(zcf) - zr[far]), st.Z0)
    closeF = zl < st.ZF
    f6, f12 = fourier_corr(zl[closeF])
    nf = int(np.sum(~closeF))
    e6f = float(np.sum(f6)) + nf * st.fcF[0]; e12f = float(np.sum(f12)) + nf * st.fcF[1]
    eps6 += e6f; eps6lo += e6f; eps12 += e12f; eps12up += e12f
    def tot(parts):
        return isum((np.stack([p[0] for p in parts]), np.stack([p[1] for p in parts])))
    third = lambda x: (dn(x[0] / 3), up(x[1] / 3))
    k3 = lambda e: float(up(e / 3 * (1 + 1e-12)))
    return dict(E=third(tot(vals)), g=third(tot(grads)), H=third(tot(hess)),
                A6=third(tot(U1)), A12=third(tot(W1)), gA6=third(tot(gU1)), gA12=third(tot(gW1)),
                eps6=k3(eps6), eps12=k3(eps12), eps6lo=k3(eps6lo), eps12up=k3(eps12up), nnear=ng)

def lam_tilde(U, W, e6, e12):
    """interval of ((W - e12)/(U + e6))^(1/6) for U, W intervals"""
    lo = float(dn(dn(dn(W[0] - e12) / up(U[1] + e6)) ** (1 / 6) * (1 - 1e-13)))
    hi = float(up(up(up(W[1] - e12) / dn(U[0] + e6)) ** (1 / 6) * (1 + 1e-13)))
    return lo, hi

def box_lower(st, par, qc, hw, lam_ok=(0.5, 2.0)):
    """rigorous lower bound of E*(q) over the box; also returns the range of the optimal scale.
    Boxes whose optimal-scale range is not inside lam_ok are not bounded (returns -inf)."""
    qc = np.asarray(qc, float); hw = np.asarray(hw, float)
    b1 = evaluate(st, par, qc, hw, 1.0, 0.0, "box")         # A6, A12 and gradients over the box at lam = 1
    c1 = evaluate(st, par, qc, hw, 1.0, 0.0, "cen")
    e6, e12 = b1["eps6"], b1["eps12"]
    # optimal-scale range: centre value and mean-value spread of log lam~ = (log(W-e12) - log(U+e6))/6
    lcl, lch = lam_tilde(c1["A6"], c1["A12"], e6, e12)
    Ub = (b1["A6"][0], up(b1["A6"][1] + e6)); Wb = (dn(b1["A12"][0] - e12), b1["A12"][1])
    dlog = iscale(1.0 / 6.0, isubm(imul(b1["gA12"], irecip_pos(Wb)), imul(b1["gA6"], irecip_pos(Ub))))
    spread = float(up(np.sum(np.maximum(np.abs(dlog[0]), np.abs(dlog[1])) * hw) * (1 + 1e-12)))
    llo = float(dn(lcl * math.exp(-spread) * (1 - 1e-13))); lhi = float(up(lch * math.exp(spread) * (1 + 1e-13)))
    if not (llo > lam_ok[0] and lhi < lam_ok[1] and np.isfinite(spread)):
        return -np.inf, dict(lb0=-np.inf, lb2=-np.inf, lam=(llo, lhi), why="scale range")
    lc_, lr_ = (llo + lhi) / 2, (lhi - llo) / 2
    lr_ = float(up(max(lr_, lhi - lc_, lc_ - llo)))
    cen = evaluate(st, par, qc, hw, lc_, 0.0, "cen")
    box = evaluate(st, par, qc, hw, lc_, lr_, "box")
    Llo = lc_ - lr_
    corr = float(up(e6 * Llo ** -6 * (1 + 1e-12) + 0.5 * e12 * Llo ** -12 * (1 + 1e-12)))
    lb0 = float(dn(box["E"][0] - corr))
    g = cen["g"]; H = box["H"]
    gm = (g[0] + g[1]) / 2; gr = up(np.maximum(g[1] - gm, gm - g[0]))
    Hm = (H[0] + H[1]) / 2; Hr = up(np.maximum(H[1] - Hm, Hm - H[0]))
    Hm = (Hm + Hm.T) / 2; Hr = up(np.maximum(Hr, Hr.T) * (1 + 1e-12))
    D = np.concatenate([[lr_], hw])
    act = D > 0
    Hy = (Hm * D[:, None] * D[None, :])[np.ix_(act, act)]
    mu = lam_min_lower(Hy)
    gy = (gm * D)[act]
    if mu > 0:
        t = np.where(np.abs(gy) <= mu, -gy * gy / (2 * mu), -np.abs(gy) + mu / 2)
    else:
        t = -np.abs(gy) + mu / 2
    quad = float(np.sum(t)) - 1e-12 * (float(np.sum(np.abs(gy))) + abs(mu) * len(gy)) - 1e-300
    lin_r = float(np.sum(gr * D)); quad_r = 0.5 * float(D @ Hr @ D)
    E0 = float(cen["E"][0])
    lb2 = E0 - corr + quad - (lin_r + quad_r) * (1 + 1e-12) - 1e-12 * (abs(E0) + corr)
    # the centre value can never exceed G(qc) <= E*(qc); E0 is a lower bound of Et at some lam, fine.
    A6 = (float(dn(b1["A6"][0] - b1["eps6lo"])), float(up(b1["A6"][1] + e6)))
    A12 = (float(dn(b1["A12"][0] - e12)), float(up(b1["A12"][1] + b1["eps12up"])))
    contrib = (D * (Hr @ D) + gr * D)[1:]
    return max(lb0, lb2), dict(lb0=lb0, lb2=lb2, mu=mu, quad=quad, lin_r=lin_r, quad_r=quad_r, contrib=contrib.tolist(),
                               lam=(llo, lhi), A6=A6, A12=A12, nnear=box["nnear"], E0=E0 - corr)
