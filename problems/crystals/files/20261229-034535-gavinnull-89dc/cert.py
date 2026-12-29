"""Rigorous box bounds for 3-layer stackings of triangular lattices (interval arithmetic, IEEE-754 doubles).

Configuration (in-plane nearest-neighbour spacing 1, oblique lateral coordinates in the basis
e1 = (1,0), e2 = (1/2, sqrt3/2)):  p = (f11, f12, h1, f21, f22, h2, f31, f32, h3).
Step k moves laterally by f_k and up by h_k.  Atoms X_i = sum_{k<=i} step_k (i = 0,1,2),
period c = step1 + step2 + step3, lattice Lambda = T + Z c (T = triangular lattice).
For a pair (i, j) and m in Z the coset Lambda + X_j - X_i + m c splits into layers; the layer
(i, j, m) has height z = mu . h and lateral offset s = mu . f with mu_k = m + [k<=j] - [k<=i].
Squared distance in oblique coordinates: q = x^2 + x y + y^2 + z^2.

A6 = (1/3) sum over ordered pairs of r^-6, A12 likewise; E* = min over scale of E = -A6^2 / (2 A12).
Every quantity is an interval [lo, hi]; every floating-point operation is rounded outward
(np.nextafter after each correctly rounded operation; sums get the a priori bound gamma_n * sum|x|).
"""
import numpy as np, math

INF = np.inf
def dn(x): return np.nextafter(x, -INF)
def up(x): return np.nextafter(x, INF)

PI_LO, PI_HI = math.pi, float(np.nextafter(math.pi, INF))          # float(pi) < pi < next double
S3_LO, S3_HI = float(dn(math.sqrt(3.0))), float(up(math.sqrt(3.0)))
U53 = 2.0 ** -53
def gam(n): return (n + 2) * U53 / (1 - (n + 2) * U53)

# ---------- interval helpers on numpy arrays (lo, hi) ----------
def iadd(a, b): return dn(a[0] + b[0]), up(a[1] + b[1])
def imul(a, b):
    p = np.stack(np.broadcast_arrays(a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]))
    return dn(p.min(0)), up(p.max(0))
def iscale(c, a):  # c exactly representable (scalar or array), product rounded outward
    p1, p2 = c * a[0], c * a[1]
    return dn(np.minimum(p1, p2)), up(np.maximum(p1, p2))
def isq(a):
    lo = np.where((a[0] <= 0) & (a[1] >= 0), 0.0, np.minimum(a[0] * a[0], a[1] * a[1]))
    return dn(lo), up(np.maximum(a[0] * a[0], a[1] * a[1]))
def irecip_pos(a): return dn(1.0 / a[1]), up(1.0 / a[0])
def ipm(a, b): return dn(a[0] * b[0]), up(a[1] * b[1])      # product of positive intervals
def isum(a, axis=0):
    lo, hi = a
    g = gam(lo.shape[axis])
    return (dn(np.sum(lo, axis=axis) - g * np.sum(np.abs(lo), axis=axis)),
            up(np.sum(hi, axis=axis) + g * np.sum(np.abs(hi), axis=axis)))
def iseg(a, starts, nmax):  # segment sums (contiguous groups)
    lo, hi = a
    g = gam(nmax)
    return (dn(np.add.reduceat(lo, starts, axis=0) - g * np.add.reduceat(np.abs(lo), starts, axis=0)),
            up(np.add.reduceat(hi, starts, axis=0) + g * np.add.reduceat(np.abs(hi), starts, axis=0)))

AREA_LO = float(dn(S3_LO / 2))
PI_S3 = (float(dn(PI_LO / S3_HI)), float(up(PI_HI / S3_LO)))  # pi / sqrt3 = pi / (2A)
RHO_T = float(up(1.0 / S3_LO))                                 # covering radius of T

_GRID = {}
def int_grid(R):
    if R not in _GRID:
        n = int(R / 0.86) + 4
        k = np.arange(-n, n + 1, dtype=float)
        a, b = np.meshgrid(k, k, indexing="ij")
        a = a.ravel(); b = b.ravel(); r2 = a * a + a * b + b * b
        o = np.argsort(r2, kind="stable")
        _GRID[R] = (a[o], b[o], r2[o])
    return _GRID[R]

def tail2d(P, n):
    """Upper bound of sum over t in T + s with |t| > P of |t|^-n, any offset s (Voronoi cells of radius
    rho = 1/sqrt3 and area A = sqrt3/2):  (2 pi / A) int_{P-2rho}^inf (t + rho) t^-n dt."""
    a = float(dn(P - 2 * RHO_T))
    v = (a ** (2 - n)) / (n - 2) + RHO_T * (a ** (1 - n)) / (n - 1)
    return float(up(2 * PI_HI / AREA_LO * v * (1 + 1e-12)))

def self_layer(P=200.0):
    """sum over t in T, t != 0, of |t|^-6 and |t|^-12 (direct sum + Voronoi tail)."""
    a, b, r2 = int_grid(P)
    q = r2[(r2 > 0) & (r2 <= P * P)]
    r = irecip_pos((q, q)); r3 = ipm(ipm(r, r), r); r6 = ipm(r3, r3)
    s6 = isum(r3); s12 = isum(r6)
    return (float(s6[0]), float(up(s6[1] + tail2d(P, 6)))), (float(s12[0]), float(up(s12[1] + tail2d(P, 12))))

SELF6, SELF12 = self_layer()

G0_LO, G0_HI = 4 * PI_LO / S3_HI * (1 - 1e-15), 4 * PI_HI / S3_LO * (1 + 1e-15)   # shortest dual vector 4pi/sqrt3

def fourier_corr(z):
    """Upper bounds (arrays) on |sum_t g(s+t) - (1/A) int g| for g = (rho^2+z^2)^-3, (rho^2+z^2)^-6, any s.
    Poisson summation: error <= (1/A) sum_{G != 0} |g^(G)| with g^(G) = (pi G^2/(4 z^2)) K_2(G z) and
    pi G^5 K_5(G z)/(1920 z^5); K_nu(x) <= sqrt(pi/(2x)) exp(-x + nu^2/(2x)).  The 6n dual points of
    hexagonal ring n have |G| in [n G0 sqrt3/2, n G0]."""
    z = np.asarray(z, float)[..., None]
    n = np.arange(1, 41, dtype=float)
    glo = n * G0_LO * S3_LO / 2; ghi = n * G0_HI
    x = glo * z
    kb = lambda nu: np.sqrt(PI_HI / (2 * x)) * np.exp(-x + nu * nu / (2 * x))
    t6 = np.sum(6 * n * PI_HI * ghi ** 2 / (4 * z * z) * kb(2), axis=-1)
    t12 = np.sum(6 * n * PI_HI * ghi ** 5 / (1920 * z ** 5) * kb(5), axis=-1)
    # rings n > 40 contribute less than e^-400 relative; absorbed by the factor 1 + 1e-9
    return t6 / AREA_LO * (1 + 1e-9), t12 / AREA_LO * (1 + 1e-9)

GM = np.array([[1, .5, 0], [.5, 1, 0], [0, 0, 1]])
PAIRS = [(i, j) for i in range(3) for j in range(3)]

class Setup:
    def __init__(s, P=10.0, Z0=2.0, ZMAX=400.0):
        s.P, s.Z0, s.ZMAX = P, Z0, ZMAX
        s.t6 = tail2d(P, 6); s.t12 = tail2d(P, 12)
        int_grid(P + 10)

def layers(st, pc, hw):
    """classify the layers (i, j, m) for the box pc +- hw: near (|z| < Z0 somewhere), far (Z0 <= |z| <= ZMAX)."""
    F = pc.reshape(3, 3); Hh = hw.reshape(3, 3)
    cz_lo = F[:, 2].sum() - Hh[:, 2].sum(); cz_hi = F[:, 2].sum() + Hh[:, 2].sum()
    assert cz_lo > 0
    mmax = int(math.ceil((st.ZMAX + cz_hi) / cz_lo)) + 1
    m = np.arange(-mmax, mmax + 1)
    mus = []
    for (i, j) in PAIRS:
        base = np.array([(k <= j) - (k <= i) for k in (1, 2, 3)], float)
        mu = m[:, None] + base[None, :]
        if i == j:
            mu = mu[m != 0]
        mus.append(mu)
    mus = np.concatenate(mus).astype(float)
    zc = mus @ F[:, 2]; zr = np.abs(mus) @ Hh[:, 2]
    zlo = np.abs(zc) - zr
    near = zlo < st.Z0
    far = (~near) & (zlo <= st.ZMAX)
    return mus, zc, zr, near, far, cz_lo

def evaluate(st, pc, hw, point=False):
    """Enclosures, over the box pc +- hw (point=True: at pc only, but with the term set of the box), of
    U = truncated A6 and W = truncated A12 (self layer + direct near-layer sums + far-layer mean field),
    their gradients and Hessians; eps6 bounds what is omitted from A6 (A6 <= U + eps6, A6 >= U - eps6lo),
    eps12 and eps12up likewise for A12 (A12 >= W - eps12, A12 <= W + eps12up).  Values are per atom."""
    pc = np.asarray(pc, float); hw = np.asarray(hw, float)
    F = pc.reshape(3, 3); Hh = hw.reshape(3, 3)
    mus, zc, zr, near, far, cz_lo = layers(st, pc, hw)
    rad = 0.0 if point else 1.0
    gU = [np.zeros(9)] * 2; gW = [np.zeros(9)] * 2
    U_parts = [(np.float64(3 * SELF6[0]), np.float64(3 * SELF6[1]))]
    W_parts = [(np.float64(3 * SELF12[0]), np.float64(3 * SELF12[1]))]
    gacc = {6: [], 12: []}; Hacc = {6: [], 12: []}
    eps6 = eps6lo = eps12 = eps12up = 0.0
    # remainder |z| > ZMAX: (mean field + Fourier) <= 2 * mean field; per pair and side
    # sum |z|^-4 <= ZMAX^-4 + ZMAX^-3 / (3 cz_lo)
    rem = 2 * (st.ZMAX ** -4 + st.ZMAX ** -3 / (3 * cz_lo))
    eps6 += 9 * 2 * PI_S3[1] * rem * (1 + 1e-9)
    # ---- near layers ----
    mN = mus[near]; ng = len(mN)
    if ng:
        xc = mN @ F[:, 0]; yc = mN @ F[:, 1]
        xc = xc - np.floor(xc); yc = yc - np.floor(yc)            # exact for dyadic data
        rx = np.abs(mN) @ Hh[:, 0]; ry = np.abs(mN) @ Hh[:, 1]
        dlat = up(np.sqrt(rx * rx + rx * ry + ry * ry) * (1 + 1e-12))
        assert dlat.max() < 8
        ag, bg, r2g = int_grid(st.P + 10)
        A = []; B = []; gid = []; starts = []
        pos = 0
        for g in range(ng):
            R = st.P + dlat[g] + 1.75
            k = np.searchsorted(r2g, R * R, side="right")
            a = ag[:k] + xc[g]; b = bg[:k] + yc[g]
            keep = (a * a + a * b + b * b) <= (st.P + dlat[g]) ** 2 * (1 + 1e-12) + 1e-12
            a = a[keep]; b = b[keep]
            starts.append(pos); pos += len(a)
            A.append(a); B.append(b); gid.append(np.full(len(a), g))
        a = np.concatenate(A); b = np.concatenate(B); gid = np.concatenate(gid); starts = np.array(starts)
        nmax = int(np.max(np.diff(np.append(starts, pos))))
        ur = rad * (rx + ry / 2)[gid]; vr = rad * ry[gid]; w2r = rad * (rx / 2 + ry)[gid]
        zcg = zc[near][gid]; zrg = rad * zr[near][gid]
        uc = a + b / 2; w2c = a / 2 + b                             # exact
        uI = (dn(uc - ur), up(uc + ur)); vI = (dn(b - vr), up(b + vr))
        zI = (dn(zcg - zrg), up(zcg + zrg)); w2I = (dn(w2c - w2r), up(w2c + w2r))
        q = iadd(iadd(isq(uI), iscale(0.75, isq(vI))), isq(zI))
        rq = irecip_pos(q)
        r2_ = ipm(rq, rq); r3 = ipm(r2_, rq); r4 = ipm(r2_, r2_); r5 = ipm(r4, rq)
        r6 = ipm(r3, r3); r7 = ipm(r6, rq); r8 = ipm(r4, r4)
        v6 = isum(r3); v12 = isum(r6)
        U_parts.append(v6); W_parts.append(v12)
        wv = [uI, w2I, zI]
        ww = {}
        for aa in range(3):
            for bb in range(aa, 3):
                ww[aa, bb] = imul(wv[aa], wv[bb])
        mm = mN[:, :, None] * mN[:, None, :]                       # (ng,3,3)
        Kg = np.repeat(2 * mN, 3, axis=1)                           # (ng,9): 2 mu_k at 3k+a
        KH = np.repeat(np.repeat(mm, 3, axis=1), 3, axis=2)         # (ng,9,9)
        for (n, fp, fpp) in ((6, iscale(-3.0, r4), iscale(12.0, r5)), (12, iscale(-6.0, r7), iscale(42.0, r8))):
            sg = [iseg(imul(fp, wv[aa]), starts, nmax) for aa in range(3)]
            S1 = iseg(fp, starts, nmax)
            Ml = [[None] * 3 for _ in range(3)]
            for aa in range(3):
                for bb in range(aa, 3):
                    S2 = iseg(imul(fpp, ww[aa, bb]), starts, nmax)
                    t = iscale(4.0, S2)
                    if GM[aa, bb] != 0:
                        t = iadd(t, iscale(2.0 * GM[aa, bb], S1))
                    Ml[aa][bb] = Ml[bb][aa] = t
            sgl = np.stack([s[0] for s in sg], 1); sgh = np.stack([s[1] for s in sg], 1)      # (ng,3)
            Mlo = np.stack([np.stack([Ml[x][y][0] for y in range(3)], -1) for x in range(3)], -2)
            Mhi = np.stack([np.stack([Ml[x][y][1] for y in range(3)], -1) for x in range(3)], -2)
            gacc[n].append(isum(iscale(Kg, (np.tile(sgl, 3), np.tile(sgh, 3)))))
            Hacc[n].append(isum(iscale(KH, (np.tile(Mlo, (1, 3, 3)), np.tile(Mhi, (1, 3, 3))))))
        eps6 += ng * st.t6; eps12up += ng * st.t12
    # ---- far layers: mean field F6 = (pi/sqrt3)|z|^-4, F12 = 0.4 (pi/sqrt3)|z|^-10 ----
    mF = mus[far]
    if len(mF):
        zcf = zc[far]; zrf = rad * zr[far]; sgn = np.sign(zcf)
        za = (dn(np.abs(zcf) - zrf), up(np.abs(zcf) + zrf))
        rz = irecip_pos(za)
        z2 = ipm(rz, rz); z4 = ipm(z2, z2); z5 = ipm(z4, rz); z6 = ipm(z4, z2)
        z8 = ipm(z4, z4); z10 = ipm(z8, z2); z11 = ipm(z10, rz); z12 = ipm(z6, z6)
        c6 = (np.full(len(zcf), PI_S3[0]), np.full(len(zcf), PI_S3[1]))
        c12 = (dn(c6[0] * 0.4), up(c6[1] * 0.4))
        U_parts.append(isum(ipm(c6, z4))); W_parts.append(isum(ipm(c12, z10)))
        for (n, d1, d2) in ((6, iscale(-4.0, ipm(c6, z5)), iscale(20.0, ipm(c6, z6))),
                            (12, iscale(-10.0, ipm(c12, z11)), iscale(110.0, ipm(c12, z12)))):
            Kg = np.zeros((len(mF), 9)); Kg[:, 2::3] = sgn[:, None] * mF
            KH = np.zeros((len(mF), 9, 9)); KH[:, 2::3, 2::3] = mF[:, :, None] * mF[:, None, :]
            gacc[n].append(isum(iscale(Kg, (d1[0][:, None], d1[1][:, None]))))
            Hacc[n].append(isum(iscale(KH, (d2[0][:, None, None], d2[1][:, None, None]))))
        f6, f12 = fourier_corr(np.maximum(dn(np.abs(zc[far]) - zr[far]), st.Z0))
        eps6 += float(np.sum(f6)) * (1 + 1e-12); eps6lo += float(np.sum(f6)) * (1 + 1e-12)
        eps12 += float(np.sum(f12)) * (1 + 1e-12); eps12up += float(np.sum(f12)) * (1 + 1e-12)
    def tot(parts):
        lo = np.stack([p[0] for p in parts]); hi = np.stack([p[1] for p in parts])
        return isum((lo, hi))
    third = lambda a: (dn(a[0] / 3), up(a[1] / 3))
    return dict(U=third(tot(U_parts)), W=third(tot(W_parts)),
                gU=third(tot(gacc[6])), gW=third(tot(gacc[12])),
                HU=third(tot(Hacc[6])), HW=third(tot(Hacc[12])),
                eps6=float(up(eps6 / 3 * (1 + 1e-12))), eps6lo=float(up(eps6lo / 3 * (1 + 1e-12))),
                eps12=float(up(eps12 / 3 * (1 + 1e-12))), eps12up=float(up(eps12up / 3 * (1 + 1e-12))),
                nnear=int(ng))

# ---------- E* = h(U, W) = -U^2 / (2 W) and the second-order box bound ----------
def h_parts(U, W):
    iW = irecip_pos(W); U2 = ipm(U, U); iW2 = ipm(iW, iW)
    return (iscale(-0.5, ipm(U2, iW)), iscale(-1.0, ipm(U, iW)), iscale(0.5, ipm(U2, iW2)),
            iscale(-1.0, iW), ipm(U, iW2), iscale(-1.0, ipm(U2, ipm(iW2, iW))))

def lam_min_lower(A):
    """rigorous lower bound of the smallest eigenvalue of a symmetric float matrix A (n x n):
    A = Q L Q^T + E (E computed, with a generous bound for its rounding); lam_min(Q L Q^T) >=
    l0 (1 -+ eta) with eta >= ||Q^T Q - I||_2; Weyl: lam_min(A) >= that - ||E||_2."""
    lam, Q = np.linalg.eigh(A)
    n = A.shape[-1]
    E = A - (Q * lam[None, :]) @ Q.T
    nA = math.sqrt(float(np.sum(A * A))); lmax = float(np.max(np.abs(lam))); nQ2 = float(np.sum(Q * Q))
    eE = math.sqrt(float(np.sum(E * E))) * (1 + 1e-10) + 1e-13 * (nA + n * lmax * max(1.0, nQ2))
    O = Q.T @ Q - np.eye(n)
    eta = math.sqrt(float(np.sum(O * O))) * (1 + 1e-10) + 1e-13 * (n + nQ2)
    l0 = float(lam[0])
    base = l0 * (1 - eta) if l0 >= 0 else l0 * (1 + eta)
    return base - eE

def box_lower(st, pc, hw):
    """rigorous lower bound of E* = min over scale of the energy per atom, over the box pc +- hw."""
    pc = np.asarray(pc, float); hw = np.asarray(hw, float)
    cen = evaluate(st, pc, hw, point=True)
    box = evaluate(st, pc, hw)
    e6, e12 = box["eps6"], box["eps12"]
    Uc = (cen["U"][0], up(cen["U"][1] + e6)); Wc = (dn(cen["W"][0] - e12), cen["W"][1])
    hval, hu, hwc, _, _, _ = h_parts(Uc, Wc)
    g = iadd(imul(hu, cen["gU"]), imul(hwc, cen["gW"]))
    UB = (box["U"][0], up(box["U"][1] + e6)); WB = (dn(box["W"][0] - e12), box["W"][1])
    hv, hu, hwv, huu, huw, hww = h_parts(UB, WB)
    gUB, gWB = box["gU"], box["gW"]
    o = lambda a, b: imul((a[0][:, None], a[1][:, None]), (b[0][None, :], b[1][None, :]))
    H = iadd(iadd(imul(hu, box["HU"]), imul(hwv, box["HW"])),
             iadd(iadd(imul(huu, o(gUB, gUB)), imul(huw, iadd(o(gUB, gWB), o(gWB, gUB)))), imul(hww, o(gWB, gWB))))
    lb0 = float(hv[0])
    gm = (g[0] + g[1]) / 2; gr = up(np.maximum(g[1] - gm, gm - g[0]))
    Hm = (H[0] + H[1]) / 2; Hr = up(np.maximum(H[1] - Hm, Hm - H[0]))
    Hm = (Hm + Hm.T) / 2; Hr = up(np.maximum(Hr, Hr.T) * (1 + 1e-12))
    D = hw
    Hy = Hm * D[:, None] * D[None, :]
    mu = lam_min_lower(Hy) if np.any(D > 0) else 0.0
    gy = gm * D
    if mu > 0:
        t = np.where(np.abs(gy) <= mu, -gy * gy / (2 * mu), -np.abs(gy) + mu / 2)
    else:
        t = -np.abs(gy) + mu / 2
    quad = float(np.sum(t)) - 1e-12 * (float(np.sum(np.abs(gy))) + abs(mu) * 9) - 1e-300
    lin_r = float(np.sum(gr * D)); quad_r = 0.5 * float(D @ Hr @ D)
    lb2 = float(hval[0]) + quad - (lin_r + quad_r) * (1 + 1e-12) - 1e-12 * abs(float(hval[0]))
    A6 = (float(dn(box["U"][0] - box["eps6lo"])), float(up(box["U"][1] + e6)))
    A12 = (float(dn(box["W"][0] - e12)), float(up(box["W"][1] + box["eps12up"])))
    return max(lb0, lb2), dict(lb0=lb0, lb2=lb2, mu=mu, Gc=(float(hval[0]), float(hval[1])),
                               A6=A6, A12=A12, nnear=box["nnear"])
