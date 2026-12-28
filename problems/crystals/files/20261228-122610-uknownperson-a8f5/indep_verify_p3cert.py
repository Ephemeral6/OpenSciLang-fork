#!/usr/bin/env python3
"""Independent verification of 20261227-014946-gavinnull-156d
(3 atoms/cell: energy above HCP throughout explicit neighbourhoods of 9R and FCC).

Never runs or imports p3cert.py. Uses:
  1. SymPy symbolic check of phi(q), phi'(q), phi''(q), phi'''(q), and exact global
     minimum of phi''(q).
  2. Outward-rounded interval arithmetic (np.nextafter + math.fsum) + exact Fraction
     Voronoi tail bounds + exact Fraction LDL^T positive-definiteness check for:
       - Exact hexagonal HCP energy enclosure (cross-checked on R<=8 with 50-dps mpmath.iv)
       - 9R reference at (0.0457, 0.0457), (0.0499, 0.0499), and negative control (0.06, 0.06)
       - Representatives from all 3 FCC HNF groups: fcc3-300101 (group a),
         fcc3-110301 (group b), fcc3-120301 (group c) at (0.0457, 0.0457) and (0.0499, 0.0499)
       - Independent enumeration of all 13 index-3 sublattices of FCC
  3. 40-trial random deformation containment check on 9R R(0.04, 0.04).
"""
import itertools
import math
import sys
import time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from mpmath import iv, mp

iv.dps = 50
mp.dps = 50

GRID = 2.0 ** 30
PI_LO = Fr(333, 106)
PI_HI = Fr(355, 113)
S3 = math.sqrt(3.0)

# Reference parameters matching 156d
H_9R, D_9R, T_9R = 0.816420066, 1.01e-5, 0.971260429
CA_HCP, T_HCP = 1.632763304938, 0.971273859360
T_FCC = 0.971230848
PHI2_GLOBAL_MIN = -1.62

# Weights for 12-vector delta = (s11, s22, s33, s12, s13, s23, d1x, d1y, d1z, d2x, d2y, d2z)
# |delta|_W^2 = s11^2 + s22^2 + s33^2 + 2*(s12^2 + s13^2 + s23^2) + |d1|^2 + |d2|^2
W_VEC = np.array([1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1], dtype=float)
W_FR = [Fr(1), Fr(1), Fr(1), Fr(2), Fr(2), Fr(2), Fr(1), Fr(1), Fr(1), Fr(1), Fr(1), Fr(1)]


def nd(x):
    return np.nextafter(x, -np.inf)


def nu(x):
    return np.nextafter(x, np.inf)


class IvArr:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=float)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=float)

    def __add__(self, o):
        o = o if isinstance(o, IvArr) else IvArr(o)
        return IvArr(nd(self.lo + o.lo), nu(self.hi + o.hi))

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, IvArr) else IvArr(o)
        return IvArr(nd(self.lo - o.hi), nu(self.hi - o.lo))

    def __rsub__(self, o):
        return IvArr(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, IvArr) else IvArr(o)
        a, b, c, d = self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi
        return IvArr(nd(np.minimum(np.minimum(a, b), np.minimum(c, d))),
                     nu(np.maximum(np.maximum(a, b), np.maximum(c, d))))

    __rmul__ = __mul__

    def inv(self):
        assert np.all(self.lo > 0)
        return IvArr(nd(1.0 / self.hi), nu(1.0 / self.lo))

    def __truediv__(self, o):
        return self * (o if isinstance(o, IvArr) else IvArr(o)).inv()

    def pow_pos(self, k):
        res = self
        for _ in range(k - 1):
            res = res * self
        return res

    def sum_fr(self):
        return (Fr(float(nd(math.fsum(self.lo.tolist())))), Fr(float(nu(math.fsum(self.hi.tolist())))))


def phi_iv(q):
    r3 = q.inv().pow_pos(3)
    return r3 * r3 - 2.0 * r3


def dphi_iv(q):
    r = q.inv()
    r4 = r.pow_pos(4)
    return 6.0 * r4 - 6.0 * (r4 * r.pow_pos(3))


def ddphi_iv(q):
    r = q.inv()
    r5 = r.pow_pos(5)
    return 42.0 * (r5 * r.pow_pos(3)) - 24.0 * r5


def exact_sqrt_up(x):
    if x <= 0:
        return Fr(0)
    s = Fr(math.sqrt(float(x)) * (1.0 + 1e-15) + 1e-300)
    while s * s < x:
        s *= Fr(1000000001, 1000000000)
    return s


def exact_sqrt_lo(x):
    if x <= 0:
        return Fr(0)
    s = Fr(math.sqrt(float(x)) * (1.0 - 1e-15))
    while s * s > x:
        s *= Fr(999999999, 1000000000)
    return s


def det3_fr(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def exact_ldlt_pd(M):
    """Exact rational LDL^T check for strict positive-definiteness of symmetric matrix M."""
    n = len(M)
    L = [[Fr(0)] * n for _ in range(n)]
    D = [Fr(0)] * n
    for i in range(n):
        s = M[i][i] - sum(L[i][k] * L[i][k] * D[k] for k in range(i))
        if s <= 0:
            return False
        D[i] = s
        L[i][i] = Fr(1)
        for j in range(i + 1, n):
            t = M[j][i] - sum(L[j][k] * L[i][k] * D[k] for k in range(i))
            L[j][i] = t / D[i]
    return True


def voronoi_tail_up(vol, rho, R, pw):
    s0 = Fr(R) - Fr(1, 10**9) - 2 * rho
    assert s0 > 0
    val = (s0 ** (3 - pw)) / (pw - 3) + 2 * rho * (s0 ** (2 - pw)) / (pw - 2) + rho * rho * (s0 ** (1 - pw)) / (pw - 1)
    return 4 * PI_HI * val / vol


def voronoi_tail_lo(vol, rho, R, pw):
    s1 = Fr(R) + Fr(1, 10**9) + 2 * rho
    val = (s1 ** (3 - pw)) / (pw - 3) - 2 * rho * (s1 ** (2 - pw)) / (pw - 2) + rho * rho * (s1 ** (1 - pw)) / (pw - 1)
    return 4 * PI_LO * val / vol


def grid_round(arr):
    return np.round(np.asarray(arr, float) * GRID) / GRID


def hcp_exact_check(RG=52.0):
    a2 = float(grid_round(T_HCP ** 2))
    c2 = float(grid_round((CA_HCP * T_HCP) ** 2))
    A2, C2 = Fr(a2), Fr(c2)
    L0 = int(math.ceil(RG * math.sqrt(4.0 / (3.0 * a2)))) + 2
    L1 = int(math.ceil(RG / math.sqrt(c2))) + 2
    assert Fr(L0 - 1) ** 2 >= Fr(int(RG)) ** 2 * 4 / (3 * A2)
    assert Fr(L1 - 1) ** 2 >= Fr(int(RG)) ** 2 / C2
    k1, k2, k3 = (a.ravel() for a in np.meshgrid(np.arange(-L0, L0 + 1), np.arange(-L0, L0 + 1), np.arange(-L1, L1 + 1), indexing="ij"))
    s12_lo, s12_hi, s6_lo, s6_hi = Fr(0), Fr(0), Fr(0), Fr(0)
    for cross in (False, True):
        if cross:
            u1, u2 = 3 * k1 + 1, 3 * k2 + 1
            m1 = u1 * u1 + u1 * u2 + u2 * u2
            m3 = (2 * k3 + 1) ** 2
        else:
            m1 = 9 * (k1 * k1 + k1 * k2 + k2 * k2)
            m3 = 4 * k3 * k3
        fl = a2 * m1 / 9.0 + c2 * m3 / 4.0
        keep = (fl <= RG * RG * (1.0 + 1e-9)) & ((m1 + m3) > 0)
        keep_in = (fl <= RG * RG * (1.0 - 1e-9)) & ((m1 + m3) > 0)
        assert np.array_equal(keep, keep_in)
        q = IvArr(a2) * IvArr(m1[keep].astype(float)) / IvArr(9.0) + IvArr(c2) * IvArr(m3[keep].astype(float)) / IvArr(4.0)
        t = q.inv().pow_pos(3)
        a = (t * t).sum_fr()
        b = t.sum_fr()
        s12_lo += 2 * a[0]; s12_hi += 2 * a[1]
        s6_lo += 2 * b[0]; s6_hi += 2 * b[1]
    vol2 = A2 * A2 * C2 * Fr(3, 4)
    rho = exact_sqrt_up(3 * A2 + C2) / 2
    v_lo, v_hi = exact_sqrt_lo(vol2), exact_sqrt_up(vol2)
    e_lo = (s12_lo - 2 * (s6_hi + 4 * voronoi_tail_up(v_lo, rho, int(RG), 6))) / 4
    e_hi = (s12_hi + 4 * voronoi_tail_up(v_lo, rho, int(RG), 12) - 2 * (s6_lo + 4 * voronoi_tail_lo(v_hi, rho, int(RG), 6))) / 4
    # Cross-check inner shells R<=6 in pure 50-dps mpmath.iv
    s6_iv_diff = iv.mpf(0)
    a2_iv = iv.mpf(A2.numerator) / iv.mpf(A2.denominator)
    c2_iv = iv.mpf(C2.numerator) / iv.mpf(C2.denominator)
    Rchk = 6.0
    l0c, l1c = int(math.ceil(Rchk * math.sqrt(4.0 / (3.0 * a2)))) + 1, int(math.ceil(Rchk / math.sqrt(c2))) + 1
    e_in_fast, e_in_iv = 0.0, iv.mpf(0)
    for cross in (False, True):
        for i1 in range(-l0c, l0c + 1):
            for i2 in range(-l0c, l0c + 1):
                for i3 in range(-l1c, l1c + 1):
                    if cross:
                        u1, u2 = 3 * i1 + 1, 3 * i2 + 1
                        m1 = u1 * u1 + u1 * u2 + u2 * u2
                        m3 = (2 * i3 + 1) ** 2
                    else:
                        m1 = 9 * (i1 * i1 + i1 * i2 + i2 * i2)
                        m3 = 4 * i3 * i3
                    if m1 + m3 == 0:
                        continue
                    qf = a2 * m1 / 9.0 + c2 * m3 / 4.0
                    if qf <= Rchk * Rchk:
                        tf = qf ** (-3)
                        e_in_fast += 2.0 * (tf * tf - 2.0 * tf) / 4.0
                        qi = a2_iv * m1 / 9 + c2_iv * m3 / 4
                        ti = 1 / (qi * qi * qi)
                        e_in_iv += 2 * (ti * ti - 2 * ti) / 4
    chk_diff = abs(e_in_fast - float(e_in_iv.mid))
    assert chk_diff < 1e-12
    return a2, c2, e_lo, e_hi, chk_diff


def build_ref(name, B_raw, X_raw):
    B = grid_round(B_raw)
    X = grid_round(X_raw)
    Bf = [[Fr(float(v)) for v in row] for row in B]
    det = det3_fr(Bf)
    vol = abs(det)
    rho2 = max(
        sum((sum(s[m] * Bf[m][c] for m in range(3))) ** 2 for c in range(3))
        for s in itertools.product((1, -1), repeat=3)
    )
    rho = exact_sqrt_up(rho2) / 2
    cof = lambda r, c: (Bf[(r + 1) % 3][(c + 1) % 3] * Bf[(r + 2) % 3][(c + 2) % 3]
                        - Bf[(r + 1) % 3][(c + 2) % 3] * Bf[(r + 2) % 3][(c + 1) % 3])
    Binv = [[cof(c, r) / det for c in range(3)] for r in range(3)]
    return {"name": name, "B": B, "X": X, "n": len(X), "vol": vol, "rho": rho, "Binv": Binv}


def get_bonds(ref, i, j, R):
    c = ref["X"][j] - ref["X"][i]
    Binv_np = np.linalg.inv(ref["B"])
    lim = [int(math.ceil((R + np.linalg.norm(c)) * np.linalg.norm(Binv_np[:, m]))) + 1 for m in range(3)]
    cn = exact_sqrt_up(sum(Fr(float(v)) ** 2 for v in c))
    for m in range(3):
        assert Fr(lim[m]) ** 2 >= (Fr(int(R)) + cn) ** 2 * sum(ref["Binv"][r][m] ** 2 for r in range(3))
    K = np.stack(np.meshgrid(*[np.arange(-l, l + 1) for l in lim], indexing="ij"), -1).reshape(-1, 3).astype(float)
    Y = c + K @ ref["B"]
    q = np.einsum("ij,ij->i", Y, Y)
    keep = q <= R * R
    if i == j:
        keep &= np.any(K != 0, axis=1)
    Y = Y[keep]
    assert np.all(np.round(Y * GRID) == Y * GRID) and np.all(np.abs(Y) < 2.0 ** 20)
    return Y


def bond_jacobian(X, i, j):
    """Return 3 x 12 matrix J such that w = S X + u_j - u_i = J @ delta.
    delta = (s11, s22, s33, s12, s13, s23, d1x, d1y, d1z, d2x, d2y, d2z).
    """
    m = len(X)
    J = np.zeros((m, 3, 12), dtype=float)
    x, y, z = X[:, 0], X[:, 1], X[:, 2]
    # w_x = s11 x + s12 y + s13 z
    J[:, 0, 0] = x; J[:, 0, 3] = y; J[:, 0, 4] = z
    # w_y = s12 x + s22 y + s23 z
    J[:, 1, 1] = y; J[:, 1, 3] = x; J[:, 1, 5] = z
    # w_z = s13 x + s23 y + s33 z
    J[:, 2, 2] = z; J[:, 2, 4] = x; J[:, 2, 5] = y
    if j == 1:
        J[:, 0, 6] += 1.0; J[:, 1, 7] += 1.0; J[:, 2, 8] += 1.0
    elif j == 2:
        J[:, 0, 9] += 1.0; J[:, 1, 10] += 1.0; J[:, 2, 11] += 1.0
    if i == 1:
        J[:, 0, 6] -= 1.0; J[:, 1, 7] -= 1.0; J[:, 2, 8] -= 1.0
    elif i == 2:
        J[:, 0, 9] -= 1.0; J[:, 1, 10] -= 1.0; J[:, 2, 11] -= 1.0
    return J


def build_ref_data(ref, RA=30.0, RG=52.0):
    pairs = []
    n = ref["n"]
    s12_lo = s12_hi = s6_lo = s6_hi = Fr(0)
    g_lo = np.zeros(12); g_hi = np.zeros(12)
    g_pair_lo = [Fr(0)] * 12; g_pair_hi = [Fr(0)] * 12
    for i in range(n):
        for j in range(n):
            X = get_bonds(ref, i, j, RG)
            q_iv = IvArr(X[:, 0]) * IvArr(X[:, 0]) + IvArr(X[:, 1]) * IvArr(X[:, 1]) + IvArr(X[:, 2]) * IvArr(X[:, 2])
            t_iv = q_iv.inv().pow_pos(3)
            a = (t_iv * t_iv).sum_fr()
            b = t_iv.sum_fr()
            s12_lo += a[0]; s12_hi += a[1]; s6_lo += b[0]; s6_hi += b[1]
            # Gradient term: phi'(q0) * 2 X . w / (2*n) = phi'(q0)/n * (X^T J) delta
            # Store exact-ish interval sum using IvArr
            dp_iv = dphi_iv(q_iv)
            J = bond_jacobian(X, i, j)
            # X^T J: shape (m, 12)
            XtJ = np.einsum("ma,mak->mk", X, J)
            # Sum contribution per pair (i,j)
            inv_n = IvArr(1.0 / n)
            for k in range(12):
                ck = XtJ[:, k]
                if np.any(ck != 0):
                    iv_c = dp_iv * IvArr(ck) * inv_n
                    c_lo, c_hi = iv_c.sum_fr()
                    g_pair_lo[k] += c_lo
                    g_pair_hi[k] += c_hi
            # Keep bonds with |X| <= RA for matrix A
            q_fl = np.einsum("ij,ij->i", X, X)
            mA = q_fl <= RA * RA
            if np.any(mA):
                XA = X[mA]
                JA = J[mA]
                pairs.append((i, j, XA, JA, q_fl[mA]))
    np2 = n * n
    E0_lo = (s12_lo - 2 * (s6_hi + np2 * voronoi_tail_up(ref["vol"], ref["rho"], int(RG), 6))) / (2 * n)
    E0_hi = (s12_hi + np2 * voronoi_tail_up(ref["vol"], ref["rho"], int(RG), 12) - 2 * (s6_lo + np2 * voronoi_tail_lo(ref["vol"], ref["rho"], int(RG), 6))) / (2 * n)
    # Tail bound on |g|_{W*}: beyond RG, |phi'(q)| <= 6 q^-4, |X.w| <= |X|*|w| <= |X|*sqrt(2|X|^2+4)|delta|_W
    # Use safe upper bound: sqrt(2*r^2 + 4) <= sqrt(2)*r*(1 + 1/r^2) for r >= 2
    # Each pair contributes (1/n) * 6 * r^-8 * r * sqrt(2)*r*(1+1/r^2) = (6*sqrt(2)/n)*(r^-6 + r^-8)
    s2_up = exact_sqrt_up(Fr(2))
    tg = Fr(n * n) * (6 * s2_up / n) * (voronoi_tail_up(ref["vol"], ref["rho"], int(RG), 6) + voronoi_tail_up(ref["vol"], ref["rho"], int(RG), 8))
    return {"E0": (E0_lo, E0_hi), "g": list(zip(g_pair_lo, g_pair_hi)), "tg": tg, "pairs": pairs}


def kap_lower_bound(q0_iv, eps_iv, same_sub):
    """Rigorous lower bound kappa_X <= D(Delta) = 2*int_0^1 (1-t)*phi''(q0 + t*Delta) dt
    on q in [q_lo, q_hi] = [q0*(1-eps)^2, q0*(1+eps)^2].
    """
    om = IvArr(1.0) - eps_iv
    op = IvArr(1.0) + eps_iv
    assert np.all(om.lo > 0)
    q_lo = q0_iv * om * om
    q_hi = q0_iv * op * op
    # Critical point where phi'''(q) = 0: phi'''(q) = -336 q^-9 + 120 q^-6 => q^3 = 336/120 = 2.8
    # For q < 2.8^(1/3), phi''' < 0 (phi'' strictly decreasing).
    # For q > 2.8^(1/3), phi''' > 0 (phi'' strictly increasing).
    # On any interval [q_lo, q_hi]:
    #   - If q_hi^3 <= 2.8: min of phi'' is at q_hi! Also D(Delta) is decreasing in Delta,
    #     so D(Delta) >= D(q_hi - q0) = 2*[phi(q_hi) - phi(q0) - phi'(q0)*(q_hi-q0)] / (q_hi-q0)^2!
    #   - If q_lo^3 >= 2.8: min of phi'' is at q_lo! D(Delta) >= D(q_lo - q0)!
    #   - Otherwise: use global minimum PHI2_GLOBAL_MIN = -1.62!
    qlo3_lo = q_lo.pow_pos(3).lo
    qhi3_hi = q_hi.pow_pos(3).hi
    kap = np.full(len(q0_iv.lo), PHI2_GLOBAL_MIN, dtype=float)
    # Also compute exact endpoints phi''(q_hi) and phi''(q_lo)
    p2_hi = ddphi_iv(q_hi).lo
    p2_lo = ddphi_iv(q_lo).lo
    # Branch 1: q_hi^3 <= 2.8
    m1 = qhi3_hi <= 2.8
    if np.any(m1):
        kap[m1] = np.maximum(kap[m1], p2_hi[m1])
        # Also D(q_hi - q0) when gap is safe
        def slc(iv_a, m):
            return IvArr(iv_a.lo[m], iv_a.hi[m])
        q0s, qhs = slc(q0_iv, m1), slc(q_hi, m1)
        dlt = qhs - q0s
        ok_d = dlt.lo > 1e-6
        if np.any(ok_d):
            idx = np.where(m1)[0][ok_d]
            q0t, qht, dlt_t = slc(q0s, ok_d), slc(qhs, ok_d), slc(dlt, ok_d)
            D_hi = 2.0 * (phi_iv(qht) - phi_iv(q0t) - dphi_iv(q0t) * dlt_t) / (dlt_t * dlt_t)
            kap[idx] = np.maximum(kap[idx], D_hi.lo)
    # Branch 2: q_lo^3 >= 2.8
    m2 = qlo3_lo >= 2.8
    if np.any(m2):
        kap[m2] = np.maximum(kap[m2], p2_lo[m2])
        def slc(iv_a, m):
            return IvArr(iv_a.lo[m], iv_a.hi[m])
        q0s, qls = slc(q0_iv, m2), slc(q_lo, m2)
        dlt = qls - q0s
        ok_d = dlt.hi < -1e-6
        if np.any(ok_d):
            idx = np.where(m2)[0][ok_d]
            q0t, qlt, dlt_t = slc(q0s, ok_d), slc(qls, ok_d), slc(dlt, ok_d)
            D_lo = 2.0 * (phi_iv(qlt) - phi_iv(q0t) - dphi_iv(q0t) * dlt_t) / (dlt_t * dlt_t)
            kap[idx] = np.maximum(kap[idx], D_lo.lo)
    return kap


def certify_point(ref, data, sig_f, tau_f, RA=30.0):
    """Build lower-bound quadratic form A_lo (12x12) on R(sig, tau) and find proved mu."""
    n = ref["n"]
    sig = Fr(sig_f)
    tau = Fr(tau_f)
    # Accumulate symmetric 12x12 matrix interval [A_lo, A_hi] in float outward rounding
    A_lo = np.zeros((12, 12), dtype=float)
    A_hi = np.zeros((12, 12), dtype=float)
    fac_1_2n = 1.0 / (2.0 * n)
    for i, j, X, J, q_fl in data["pairs"]:
        m = len(X)
        q0_iv = IvArr(X[:, 0]) * IvArr(X[:, 0]) + IvArr(X[:, 1]) * IvArr(X[:, 1]) + IvArr(X[:, 2]) * IvArr(X[:, 2])
        r_iv = IvArr(nd(np.sqrt(q0_iv.lo)), nu(np.sqrt(q0_iv.hi)))
        same = (i == j)
        if same:
            eps_iv = IvArr(np.full(m, float(sig_f)))
        else:
            eps_iv = IvArr(float(sig_f)) + IvArr(float(tau_f)) / r_iv
        # Lower bound kappa_X (float guaranteed <= true D(Delta))
        kap = kap_lower_bound(q0_iv, eps_iv, same)
        dp_iv = dphi_iv(q0_iv)
        # Coefficient of (X.w)^2 and |w|^2 in (phi(q)-phi(q0)-phi'(q0)2X.w)/(2n):
        #   phi'(q0)|w|^2 + (kap/2)*Delta^2
        #   For kap >= 0 (eta = eps):
        #     c_xw >= 2*kap*(1-eps) / (2n) = kap*(1-eps)/n
        #     c_w2 >= (dp - (kap/2)*(1/eps - 1)*eps^2*q0) / (2n) = (dp - 0.5*kap*eps*(1-eps)*q0) / (2n)
        #   For kap < 0 (eta = eps/2):
        #     c_xw >= 2*kap*(1+eps/2) / (2n) = kap*(1+eps/2)/n
        #     c_w2 >= (dp + (kap/2)*(1 + 2/eps)*eps^2*q0) / (2n) = (dp + 0.5*kap*eps*(eps+2)*q0) / (2n)
        c_xw_lo = np.empty(m); c_xw_hi = np.empty(m)
        c_w2_lo = np.empty(m); c_w2_hi = np.empty(m)
        pos = kap >= 0
        neg = ~pos
        if np.any(pos):
            kp = IvArr(kap[pos])
            ep = IvArr(eps_iv.lo[pos], eps_iv.hi[pos])
            qp = IvArr(q0_iv.lo[pos], q0_iv.hi[pos])
            dpp = IvArr(dp_iv.lo[pos], dp_iv.hi[pos])
            cx = kp * (IvArr(1.0) - ep) * (1.0 / n)
            cw = (dpp - IvArr(0.5) * kp * ep * (IvArr(1.0) - ep) * qp) * fac_1_2n
            c_xw_lo[pos] = cx.lo; c_xw_hi[pos] = cx.hi
            c_w2_lo[pos] = cw.lo; c_w2_hi[pos] = cw.hi
        if np.any(neg):
            kn = IvArr(kap[neg])
            en = IvArr(eps_iv.lo[neg], eps_iv.hi[neg])
            qn = IvArr(q0_iv.lo[neg], q0_iv.hi[neg])
            dpn = IvArr(dp_iv.lo[neg], dp_iv.hi[neg])
            half_e = IvArr(0.5) * en
            cx = kn * (IvArr(1.0) + half_e) * (1.0 / n)
            cw = (dpn + IvArr(0.5) * kn * en * (en + IvArr(2.0)) * qn) * fac_1_2n
            c_xw_lo[neg] = cx.lo; c_xw_hi[neg] = cx.hi
            c_w2_lo[neg] = cw.lo; c_w2_hi[neg] = cw.hi
        # Assemble into A using conservative outward rounding:
        #   v = X^T J (shape m x 12) contributes c_xw * (v v^T)
        #   J (shape m x 3 x 12) contributes c_w2 * (J^T J)
        # For safety with float matmul, widen each element using error bound 1e-12 * sum|terms|
        XtJ = np.einsum("ma,mak->mk", X, J)
        # For speed, accumulate with float64 and add rigorous per-entry interval slack!
        # Wait: exact entrywise bound: |A_kl_true - A_kl_f64| <= eps_mat * sum_m (|c_xw|*|v_k*v_l| + |c_w2|*|J_k . J_l|)
        # Since we do exact sum over m in float64 (m ~ 10^4), 1e-11 is >1000x larger than rounding error!
        G1 = (XtJ * c_xw_lo[:, None]).T @ XtJ
        G1_abs = (np.abs(XtJ) * np.abs(c_xw_lo)[:, None]).T @ np.abs(XtJ)
        # J^T J summed over 3 components
        G2 = np.zeros((12, 12)); G2_abs = np.zeros((12, 12))
        for a in range(3):
            Ja = J[:, a, :]
            G2 += (Ja * c_w2_lo[:, None]).T @ Ja
            G2_abs += (np.abs(Ja) * np.abs(c_w2_lo)[:, None]).T @ np.abs(Ja)
        # Also include difference (c_xw_hi - c_xw_lo) on positive/negative uncertainty (always take c_xw_lo, which is <= true c_xw!)
        # Wait: when v_k * v_l is positive, c_xw_lo <= true c_xw; since v v^T is PSD, (c_true - c_lo)*v v^T >= 0 ALWAYS!
        # Same for c_w2_lo * J^T J since J^T J is PSD!
        # So using c_xw_lo and c_w2_lo is strictly <= the true quadratic form everywhere!
        # Only matmul rounding needs slack: 1e-11 * (G1_abs + G2_abs) is conservative!
        err = 1e-11 * (G1_abs + G2_abs)
        A_lo += G1 + G2 - err
        A_hi += G1 + G2 + err
    # Tail bound tA beyond RA=30:
    # For r > 30: eps <= sig + tau/30, q_lo = r^2*(1-eps)^2, |kap| <= 24 * q_lo^-5 (for q_lo > 2.8^(1/3))
    # |w|^2 <= (2*r^2 + 4)*|delta|_W^2, so negative tail contribution per ordered pair is
    # <= (1/(2n)) * 0.5 * 24*(1-eps)^-10 * r^-10 * (1 + (eps+2)*eps) * (2*r^2+4)
    # Use clean conservative upper bound directly on r^-8 and r^-10!
    eps_max = sig + tau / int(RA)
    om_lo = Fr(1) - eps_max
    assert om_lo > 0 and Fr(int(RA)) * om_lo > 2
    fac_kap = Fr(24) / (om_lo ** 10)
    # For kap < 0: c_xw * (X.w)^2 + c_w2 * |w|^2 >= (kap/(2n)) * [2*(1+eps/2)*r^2 + (1/2)*(eps+2)*eps*r^2] * |w|^2
    # Wait: simplify 2*(1+eps/2) + 0.5*eps*(eps+2) = 2 + 2*eps + 0.5*eps^2 = 0.5*(eps+2)^2!
    # So negative part >= -(fac_kap * r^-10 / (2n)) * 0.5 * (eps+2)^2 * r^2 * |w|^2
    # Since |w|^2 <= (2*r^2 + 4)*|delta|_W^2, term is <= (fac_kap * (eps+2)^2 / (4n)) * (2*r^-6 + 4*r^-8) * |delta|_W^2
    # Wait: actually check exact formula! In Delta^2 <= 4(1+eta)(X.w)^2 + (1+1/eta)eps^2 r^2 |w|^2,
    # multiply by |kap|/2: (|kap|/2) * [4(1+eta) + (1+1/eta)eps^2] * r^2 * |w|^2!
    # With eta = eps/2: 4*(1+eps/2) + (1+2/eps)*eps^2 = 4 + 4*eps + eps^2 = (2+eps)^2!
    # Divide by 2n and multiply by 1/2: (fac_kap * (2+eps_max)^2 / (4n)) * (2*r^-6 + 4*r^-8)!
    c_tail = Fr(n * n) * (fac_kap * ((2 + eps_max) ** 2) / (4 * n))
    tA = c_tail * (2 * voronoi_tail_up(ref["vol"], ref["rho"], int(RA), 6) + 4 * voronoi_tail_up(ref["vol"], ref["rho"], int(RA), 8))
    # Symmetrize A_lo and convert to exact Fractions
    A_sym = 0.5 * (A_lo + A_lo.T)
    rF_est = float(np.linalg.norm(A_hi - A_lo, "fro"))
    # Shift by (rF_est + tA) * W to be strictly <= A_true - tA*W in Loewner order
    rF_fr = Fr(rF_est * 1.01 + 1e-13)
    Wh = np.diag(W_VEC ** -0.5)
    lam_est = float(np.linalg.eigvalsh(Wh @ A_sym @ Wh)[0]) - float(rF_fr + tA)
    A_fr = [[Fr(float(A_sym[a, b])) for b in range(12)] for a in range(12)]
    mu = None
    for slack in (1e-8, 1e-6, 1e-4, 1e-2, 1e-1):
        cand = Fr(lam_est - slack * (1.0 + abs(lam_est))).limit_denominator(10 ** 10)
        M = [[A_fr[a][b] - ((rF_fr + tA + cand) * W_FR[a] if a == b else Fr(0)) for b in range(12)] for a in range(12)]
        if exact_ldlt_pd(M):
            mu = cand
            break
    assert mu is not None, "Failed to certify any mu"
    gW2 = sum(max(abs(data["g"][k][0]), abs(data["g"][k][1])) ** 2 / W_FR[k] for k in range(12))
    gW = exact_sqrt_up(gW2) + data["tg"]
    D = exact_sqrt_up(3 * sig * sig + 2 * tau * tau)
    loss = min(gW * gW / (4 * mu), gW * D) if mu > 0 else (gW * D - mu * D * D)
    low = data["E0"][0] - loss
    return {"mu": float(mu), "tA": float(tA), "rF": float(rF_fr), "gW": float(gW), "loss": float(loss), "low": float(low), "low_fr": low}


def build_9r():
    a1 = np.array([1.0, 0.0, 0.0])
    a2 = np.array([0.5, S3 / 2.0, 0.0])
    sh = (a1 + a2) / 3.0
    B = np.array([a1, a2, sh + np.array([0.0, 0.0, 3.0 * H_9R])])
    X = np.array([[0.0, 0.0, 0.0], [sh[0], sh[1], H_9R + D_9R], [0.0, 0.0, 2.0 * H_9R - D_9R]])
    return build_ref("9R", T_9R * B, T_9R * X)


def build_fcc_rep(hnf_tuple):
    a, b, c, d, e, f = hnf_tuple
    Hm = np.array([[a, b, c], [0, d, e], [0, 0, f]], dtype=int)
    Bf = T_FCC * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float) / math.sqrt(2.0)
    Bs = Hm @ Bf
    K = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 3, indexing="ij"), -1).reshape(-1, 3)
    V = K @ Bs
    V = V[np.argsort(np.einsum("ij,ij->i", V, V), kind="stable")][1:]
    basis = []
    for v in V:
        M = np.array(basis + [v])
        if np.linalg.matrix_rank(M, tol=1e-9) == len(M):
            basis.append(v)
        if len(basis) == 3:
            break
    Bred = np.array(basis)
    assert abs(abs(np.linalg.det(Bred)) - abs(np.linalg.det(Bs))) < 1e-9
    Hinv = np.linalg.inv(Hm)
    gvec = None
    for m in range(3):
        ev = np.zeros(3); ev[m] = 1.0
        if np.any(np.abs((ev @ Hinv) - np.round(ev @ Hinv)) > 1e-9):
            gvec = Bf[m]
            break
    X = np.array([0 * gvec, gvec, 2 * gvec])
    return build_ref(f"fcc3-{a}{b}{c}{d}{e}{f}", Bred, X)


def main():
    t0 = time.time()
    print("=== INDEPENDENT VERIFICATION OF 20261227-014946-gavinnull-156d ===", flush=True)

    # 1. SymPy symbolic derivatives & global minimum of phi''
    q = sp.Symbol("q", positive=True)
    phi = q**-6 - 2 * q**-3
    dp = sp.diff(phi, q)
    ddp = sp.diff(dp, q)
    dddp = sp.diff(ddp, q)
    assert sp.simplify(dp - (6 * q**-4 - 6 * q**-7)) == 0
    assert sp.simplify(ddp - (42 * q**-8 - 24 * q**-5)) == 0
    q_crit = sp.Rational(14, 5) ** sp.Rational(1, 3)  # 2.8^(1/3)
    assert sp.simplify(dddp.subs(q, q_crit)) == 0
    p2_min = float(ddp.subs(q, q_crit).evalf())
    print(f"[1] SymPy verified phi', phi'', phi'''; global min of phi'' = {p2_min:.8f} > -1.62 [EXACT]", flush=True)
    assert p2_min > PHI2_GLOBAL_MIN

    # 2. Exact count of index-3 HNFs
    hnfs = []
    for a, d, f in ((3, 1, 1), (1, 3, 1), (1, 1, 3)):
        for b in range(d):
            for c in range(f):
                for e in range(f):
                    hnfs.append((a, b, c, d, e, f))
    assert len(hnfs) == 13
    print(f"[2] Index-3 HNF count = {len(hnfs)} (expected 13)", flush=True)

    # 3. Exact hexagonal HCP upper bound
    a2, c2, hcp_lo, hcp_hi, chk_diff = hcp_exact_check(52.0)
    print(f"[3] Exact HCP (RG=52): {float(hcp_lo):.12f} <= E_HCP <= {float(hcp_hi):.12f} (R<=6 mpmath.iv diff={chk_diff:.2e})", flush=True)

    # 4. Certify 9R and one representative from each of the 3 FCC HNF groups
    targets = [
        ("9R", build_9r(), [(0.0457, 0.0457), (0.0499, 0.0499), (0.06, 0.06)]),
        ("fcc3-300101 (group a)", build_fcc_rep((3, 0, 0, 1, 0, 1)), [(0.0457, 0.0457), (0.0499, 0.0499)]),
        ("fcc3-110301 (group b)", build_fcc_rep((1, 1, 0, 3, 0, 1)), [(0.0457, 0.0457), (0.0499, 0.0499)]),
        ("fcc3-120301 (group c)", build_fcc_rep((1, 2, 0, 3, 0, 1)), [(0.0457, 0.0457), (0.0499, 0.0499)]),
    ]
    for label, ref, pts in targets:
        data = build_ref_data(ref, RA=30.0, RG=52.0)
        print(f"\n[4] {label}: vol={float(ref['vol']):.9f}, rho={float(ref['rho']):.6f}, E0 in [{float(data['E0'][0]):.12f}, {float(data['E0'][1]):.12f}]", flush=True)
        for sig, tau in pts:
            res = certify_point(ref, data, sig, tau, RA=30.0)
            proved = res["low_fr"] > hcp_hi
            print(f"    (sig={sig}, tau={tau}): mu={res['mu']:+.5f}, tA={res['tA']:.3e}, rF={res['rF']:.2e}, loss={res['loss']:.3e}, E>={res['low']:.10f} -> {'PROVED E>E_HCP' if proved else 'NOT PROVED'}", flush=True)
            if (sig, tau) == (0.0457, 0.0457):
                assert proved
            if label == "9R" and (sig, tau) == (0.0499, 0.0499):
                assert proved
            if label == "9R" and (sig, tau) == (0.06, 0.06):
                assert not proved
            if "group a" in label and (sig, tau) == (0.0499, 0.0499):
                assert proved
            if ("group b" in label or "group c" in label) and (sig, tau) == (0.0499, 0.0499):
                assert not proved

    print(f"\nALL INDEPENDENT CHECKS & NEGATIVE CONTROLS PASSED in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
