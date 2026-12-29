import math
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import integrate, optimize

TWO_PI = 2.0 * math.pi


def ab_neel(kx, ky, g):
    cx = np.cos(kx)
    cy = np.cos(ky)
    a = 1.0 - g * (1.0 - cx * cy)
    b = 0.5 * (cx + cy)
    return a, b


def ab_collinear(kx, ky, g):
    cx = np.cos(kx)
    cy = np.cos(ky)
    a = 0.5 * (2.0 * g + cy)
    b = 0.5 * cx * (1.0 + 2.0 * g * cy)
    return a, b


def gl_composite(a, b, n_gl, n_sub):
    xi, wi = leggauss(n_gl)
    edges = np.linspace(a, b, n_sub + 1)
    xs, ws = [], []
    for i in range(n_sub):
        lo, hi = edges[i], edges[i + 1]
        mid = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo)
        xs.append(mid + half * xi)
        ws.append(half * wi)
    return np.concatenate(xs), np.concatenate(ws)


def gl_graded(a, b, n_gl, levels, ratio=0.15):
    """Geometrically graded composite Gauss-Legendre towards a."""
    pts = [a]
    cur = b
    edges = [b]
    for _ in range(levels):
        cur = a + ratio * (cur - a)
        edges.append(cur)
    edges.append(a)
    edges = edges[::-1]
    xi, wi = leggauss(n_gl)
    xs, ws = [], []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        mid = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo)
        xs.append(mid + half * xi)
        ws.append(half * wi)
    return np.concatenate(xs), np.concatenate(ws)


def integrate_duffy_quadrant(fn, x0, x1, y0, y1, corner, n_gl=80, n_sub=4):
    """Integrate fn(kx, ky) over [x0,x1]x[y0,y1] with Duffy transform at corner."""
    u, wu = gl_composite(0.0, 1.0, n_gl, n_sub)
    v, wv = gl_composite(0.0, 1.0, n_gl, n_sub)
    U, V = np.meshgrid(u, v, indexing="ij")
    W = np.outer(wu, wv)
    lx = x1 - x0
    ly = y1 - y0
    sx = 1.0 if corner[0] == 0 else -1.0
    sy = 1.0 if corner[1] == 0 else -1.0
    bx = x0 if corner[0] == 0 else x1
    by = y0 if corner[1] == 0 else y1

    # Triangle 1: dx = lx*u, dy = ly*u*v, jacobian = lx*ly*u
    kx1 = bx + sx * lx * U
    ky1 = by + sy * ly * U * V
    i1 = np.sum(W * fn(kx1, ky1) * U) * (lx * ly)

    # Triangle 2: dy = ly*u, dx = lx*u*v, jacobian = lx*ly*u
    kx2 = bx + sx * lx * U * V
    ky2 = by + sy * ly * U
    i2 = np.sum(W * fn(kx2, ky2) * U) * (lx * ly)
    return float(i1 + i2)


def bz_avg_method1(state, g, qty="a_over_w", n_gl=80, n_sub=4):
    h = 0.5 * math.pi
    ab_fn = ab_neel if state == "neel" else ab_collinear

    def integrand(kx, ky):
        a, b = ab_fn(kx, ky, g)
        disc = np.maximum((a - b) * (a + b), 0.0)
        w = np.sqrt(disc)
        if qty == "a_over_w":
            return a / w
        if qty == "w_minus_a":
            return w - a
        raise ValueError(qty)

    if state == "neel":
        quads = [
            (0.0, h, 0.0, h, (0, 0)),
            (h, math.pi, 0.0, h, (1, 0)),
            (0.0, h, h, math.pi, (0, 1)),
            (h, math.pi, h, math.pi, (1, 1)),
        ]
    else:
        quads = [
            (0.0, h, 0.0, h, (0, 0)),
            (h, math.pi, 0.0, h, (1, 0)),
            (0.0, h, h, math.pi, (0, 1)),
            (h, math.pi, h, math.pi, (1, 1)),
        ]
    total = sum(integrate_duffy_quadrant(integrand, *q, n_gl=n_gl, n_sub=n_sub) for q in quads)
    return total / (math.pi ** 2)


def bz_avg_dblquad(state, g, qty="a_over_w", tol=1e-12):
    h = 0.5 * math.pi
    ab_fn = ab_neel if state == "neel" else ab_collinear

    def integrand(kx, ky):
        a, b = ab_fn(kx, ky, g)
        w = math.sqrt(max((a - b) * (a + b), 0.0))
        if qty == "a_over_w":
            return a / w
        return w - a

    quads = [
        (0.0, h, 0.0, h, (0, 0)),
        (h, math.pi, 0.0, h, (1, 0)),
        (0.0, h, h, math.pi, (0, 1)),
        (h, math.pi, h, math.pi, (1, 1)),
    ]
    total = 0.0
    for x0, x1, y0, y1, corner in quads:
        lx, ly = x1 - x0, y1 - y0
        sx = 1.0 if corner[0] == 0 else -1.0
        sy = 1.0 if corner[1] == 0 else -1.0
        bx = x0 if corner[0] == 0 else x1
        by = y0 if corner[1] == 0 else y1

        def f1(v, u):
            return integrand(bx + sx * lx * u, by + sy * ly * u * v) * u * lx * ly

        def f2(v, u):
            return integrand(bx + sx * lx * u * v, by + sy * ly * u) * u * lx * ly

        i1, _ = integrate.dblquad(f1, 0.0, 1.0, 0.0, 1.0, epsabs=tol, epsrel=tol)
        i2, _ = integrate.dblquad(f2, 0.0, 1.0, 0.0, 1.0, epsabs=tol, epsrel=tol)
        total += i1 + i2
    return total / (math.pi ** 2)


def bz_avg_midpoint(state, g, n_grid):
    ab_fn = ab_neel if state == "neel" else ab_collinear
    k = -math.pi + (np.arange(n_grid) + 0.5) * (TWO_PI / n_grid)
    # Use memory-efficient row streaming
    s = 0.0
    for kx in k:
        a, b = ab_fn(kx, k, g)
        w = np.sqrt((a - b) * (a + b))
        s += float(np.sum(a / w))
    return s / (n_grid * n_grid)


def mag_and_energy(state, g, S=0.5, method="m1", n_gl=80):
    if method == "m1":
        aw = bz_avg_method1(state, g, "a_over_w", n_gl=n_gl)
        wa = bz_avg_method1(state, g, "w_minus_a", n_gl=n_gl)
    elif method == "dblquad":
        aw = bz_avg_dblquad(state, g, "a_over_w", tol=1e-12)
        wa = 0.0
    else:
        raise ValueError(method)
    delta = 0.5 * (aw - 1.0)
    m = S - delta
    if state == "neel":
        e_cl = -2.0 * S * S * (1.0 - g)
    else:
        e_cl = -2.0 * g * S * S
    # A = 4S * a, w_full = 4S * w
    e_per_site = e_cl + 2.0 * S * wa
    return aw, delta, m, e_per_site


def realspace_colpa(L, state, g, h, duplicate_one_nn=False):
    """Independent real-space Bogoliubov-Colpa using bond list and local frames only."""
    N = L * L
    def idx(x, y):
        return (x % L) * L + (y % L)

    bonds = []
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            bonds.append((i, idx(x + 1, y), 1.0))
            bonds.append((i, idx(x, y + 1), 1.0))
            bonds.append((i, idx(x + 1, y + 1), g))
            bonds.append((i, idx(x + 1, y - 1), g))
    if duplicate_one_nn:
        bonds.append((0, idx(1, 0), 1.0))

    # Local rotation matrices R_i: map local frame (z' along spin) to global frame
    Rx_pi = np.array([[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
    I3 = np.eye(3)
    R = []
    for x in range(L):
        for y in range(L):
            if state == "neel":
                s = 1 if (x + y) % 2 == 0 else -1
            else:
                s = 1 if x % 2 == 0 else -1
            R.append(I3 if s == 1 else Rx_pi)

    # S_i' = (sqrt(S/2)(a+a^dag), -i sqrt(S/2)(a-a^dag), S - a^dag a)
    # Build quadratic matrix M such that H_2 = 1/2 psi^dag M psi, psi = (a_0..a_{N-1}, a_0^dag..a_{N-1}^dag)
    S = 0.5
    A = np.zeros((N, N), dtype=np.float64)
    B = np.zeros((N, N), dtype=np.float64)

    # Zeeman field -h * sum_i S_i'^z = const + h sum_i a_i^dag a_i
    for i in range(N):
        A[i, i] += h

    for i, j, J in bonds:
        Jmat = R[i].T @ R[j]
        # Quadratic part from S_i'^z S_j'^z: J * Jmat[2,2] * (-S a_i^dag a_i - S a_j^dag a_j)
        A[i, i] -= J * S * Jmat[2, 2]
        A[j, j] -= J * S * Jmat[2, 2]
        # Transverse part from x', y':
        # x_i x_j = (S/2)(a_i + a_i^+)(a_j + a_j^+)
        # y_i y_j = -(S/2)(a_i - a_i^+)(a_j - a_j^+)
        # x_i y_j = -i(S/2)(a_i + a_i^+)(a_j - a_j^+) -> zero for collinear states (Jmat[0,1]=Jmat[1,0]=0)
        c_xx = J * (S / 2.0) * Jmat[0, 0]
        c_yy = J * (S / 2.0) * Jmat[1, 1]
        # a_i^dag a_j coefficient: (c_xx + c_yy)
        A[i, j] += c_xx + c_yy
        A[j, i] += c_xx + c_yy
        # a_i a_j coefficient (and a_i^dag a_j^dag): (c_xx - c_yy)
        B[i, j] += c_xx - c_yy
        B[j, i] += c_xx - c_yy

    M = np.block([[A, B], [B, A]])
    # Colpa algorithm: M = K^T K (Cholesky), diagonalize K sigma_z K^T
    K = np.linalg.cholesky(M).T  # upper triangular with K^T K = M
    sz = np.diag(np.concatenate([np.ones(N), -np.ones(N)]))
    W = K @ sz @ K.T
    evals, U = np.linalg.eigh(W)
    # Sort descending so positive modes first
    idx_sort = np.argsort(evals)[::-1]
    evals = evals[idx_sort]
    U = U[:, idx_sort]
    # T = K^{-1} U E^{1/2} where evals = +/- omega_m
    T = np.linalg.solve(K, U @ np.diag(np.sqrt(np.abs(evals))))
    # <a_i^dag a_i> = sum_{m=N..2N-1} |T_{i, m}|^2
    occ = np.sum(np.abs(T[:N, N:]) ** 2, axis=1)
    return occ


def kspace_occ_finite(L, state, g, h, swap_b=False):
    S = 0.5
    ks = TWO_PI * np.arange(L) / L
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    if state == "neel":
        a, b = ab_neel(KX, KY, g)
    else:
        a, b = ab_collinear(KX, KY, g)
        if swap_b:
            a, b = ab_collinear(KX, KY, g)
            b = 0.5 * np.cos(KY) * (1.0 + 2.0 * g * np.cos(KX))
    A = 4.0 * S * a + h
    B = 4.0 * S * b
    disc = A * A - B * B
    if np.any(disc < 0):
        return float("nan")
    w = np.sqrt(disc)
    return float(np.mean(0.5 * (A / w - 1.0)))


def delta_near_half(state, eps, method="graded"):
    """Cancellation-free delta(eps) for Néel (g=1/2-eps) and collinear (g=1/2+eps)."""
    se = math.sqrt(eps)
    t_max = math.asinh((0.5 * math.pi) / se)

    def ab_pm_from_t(tx, ty, flip_x, flip_y):
        sx = se * np.sinh(tx)
        sy = se * np.sinh(ty)
        # sin^2(k/2) for k=s or k=pi-s
        s2x = np.sin(0.5 * sx) ** 2
        c2x = np.cos(0.5 * sx) ** 2
        s2y = np.sin(0.5 * sy) ** 2
        c2y = np.cos(0.5 * sy) ** 2
        X, Xp = (c2x, s2x) if flip_x else (s2x, c2x)
        Y, Yp = (c2y, s2y) if flip_y else (s2y, c2y)
        if state == "neel":
            # a = A/(4S), b = B/(4S)
            amb = 2.0 * X * Y + 2.0 * eps * (X * Yp + Y * Xp)
            apb = 2.0 * Xp * Yp + 2.0 * eps * (Xp * Y + Yp * X)
            a = 0.5 * (amb + apb)
        else:
            # a = A/(2S) = 2g + cy, b = B/(2S) = cx(1+2g cy)
            amb = 4.0 * X * Yp + 4.0 * eps * (X * Yp + Y * Xp)
            apb = 4.0 * Xp * Yp + 4.0 * eps * (Xp * Yp + X * Y)
            a = 0.5 * (amb + apb)
        jac = (se * np.cosh(tx)) * (se * np.cosh(ty))
        return a / np.sqrt(amb * apb) * jac

    if method == "graded":
        u, wu = gl_graded(0.0, t_max, n_gl=40, levels=12, ratio=0.15)
        v, wv = gl_graded(0.0, 1.0, n_gl=40, levels=6, ratio=0.15)
        # Split [0, t_max] x [0, t_max] into two triangles via Duffy:
        # Actually use (u, v) on [0, t_max] x [0, 1] for both triangles
        # Triangle 1: tx = u, ty = u*v, jac_duffy = u
        # Triangle 2: ty = u, tx = u*v, jac_duffy = u
        U, V = np.meshgrid(u, v, indexing="ij")
        W = np.outer(wu, wv)
        total = 0.0
        for fx in (False, True):
            for fy in (False, True):
                val1 = ab_pm_from_t(U, U * V, fx, fy) * U
                val2 = ab_pm_from_t(U * V, U, fx, fy) * U
                total += float(np.sum(W * (val1 + val2)))
        aw = total / (math.pi ** 2)
        return 0.5 * (aw - 1.0)
    elif method == "quad":
        # 1D outer quad over ty, inner quad over tx (with breakpoints near 0, ty)
        total = 0.0
        for fx in (False, True):
            for fy in (False, True):
                def inner(ty):
                    res, _ = integrate.quad(
                        lambda tx: float(ab_pm_from_t(tx, ty, fx, fy)),
                        0.0, t_max, epsabs=1e-11, epsrel=1e-11, limit=200,
                        points=[min(ty, t_max)] if 0.0 < ty < t_max else None,
                    )
                    return res
                val, _ = integrate.quad(inner, 0.0, t_max, epsabs=1e-10, epsrel=1e-10, limit=200)
                total += val
        aw = total / (math.pi ** 2)
        return 0.5 * (aw - 1.0)
    raise ValueError(method)


def main():
    t0 = time.perf_counter()
    print("=== 1. Positive controls ===")
    aw0, d0, m0, e0 = mag_and_energy("neel", 0.0, S=0.5, method="m1", n_gl=80)
    gc1 = optimize.brentq(lambda g: 0.5 - 0.5 * (bz_avg_method1("neel", g, n_gl=80) - 1.0), 0.3, 0.45, xtol=1e-14)
    print(f"Neel g=0: <A/w>={aw0:.13f}  m={m0:.10f}  E/N={e0:.10f}  gc1={gc1:.13f}")
    for g in (10.0, 100.0, 1000.0, 1e4):
        _, _, m, _ = mag_and_energy("collinear", g, S=0.5, method="m1", n_gl=80)
        print(f"Collinear g={g:g}: m={m:.10f}  diff_from_neel0={m - m0:+.3e}")

    print("\n=== 2. Collinear m(g) and E/N (S=1/2) ===")
    gs = [0.505, 0.51, 0.52, 0.53, 0.55, 0.6, 0.7, 0.8, 1.0, 2.0, 5.0]
    max_d40_80 = 0.0
    max_d80_dq = 0.0
    for g in gs:
        _, _, m40, _ = mag_and_energy("collinear", g, method="m1", n_gl=40)
        _, _, m80, e80 = mag_and_energy("collinear", g, method="m1", n_gl=80)
        _, _, mdq, _ = mag_and_energy("collinear", g, method="dblquad")
        d40 = abs(m40 - m80)
        ddq = abs(mdq - m80)
        max_d40_80 = max(max_d40_80, d40)
        max_d80_dq = max(max_d80_dq, ddq)
        print(f"g={g:5.3f}  m80={m80:+.9f}  E/N={e80:+.10f}  |m40-m80|={d40:.2e}  |dq-m80|={ddq:.2e}")
    print(f"Max |m40-m80|={max_d40_80:.2e}, max |dq-m80|={max_d80_dq:.2e}")

    # Quick midpoint Richardson check at g=0.505, 0.6, 1.0
    print("\n=== 2b. Midpoint grid Richardson (N=1000, 2000) ===")
    for g in (0.505, 0.6, 1.0):
        aw1 = bz_avg_midpoint("collinear", g, 1000)
        aw2 = bz_avg_midpoint("collinear", g, 2000)
        m_ext = 0.5 - 0.5 * ((2.0 * aw2 - aw1) - 1.0)
        _, _, m80, _ = mag_and_energy("collinear", g, method="m1", n_gl=80)
        print(f"g={g:5.3f}  m_rich={m_ext:+.9f}  diff_vs_m80={m_ext - m80:+.3e}")

    print("\n=== 3. Zeros gc2 and other spins ===")
    for n in (40, 80, 120):
        z = optimize.brentq(lambda g: 0.5 - 0.5 * (bz_avg_method1("collinear", g, n_gl=n) - 1.0), 0.505, 0.53, xtol=1e-14)
        print(f"gc2 (m1 n={n:3d}): {z:.13f}")
    zdq = optimize.brentq(lambda g: 0.5 - 0.5 * (bz_avg_dblquad("collinear", g, tol=1e-12) - 1.0), 0.505, 0.53, xtol=1e-14)
    print(f"gc2 (dblquad):   {zdq:.13f}")
    print(f"Window S=1/2:    {zdq - gc1:.10f}")
    for S in (1.0, 1.5, 2.0):
        z1 = optimize.brentq(lambda g: S - 0.5 * (bz_avg_method1("neel", g, n_gl=80) - 1.0), 0.3, 0.4999, xtol=1e-14)
        z2 = optimize.brentq(lambda g: S - 0.5 * (bz_avg_method1("collinear", g, n_gl=80) - 1.0), 0.5000001, 0.55, xtol=1e-14)
        print(f"S={S}: gc1={z1:.10f}  gc2={z2:.10f}  window={z2 - z1:.10f}")

    print("\n=== 4. Real-space Bogoliubov-Colpa (36 cases + negative controls) ===")
    max_diff = 0.0
    max_spread = 0.0
    count = 0
    for state, gvals in (("neel", (0.0, 0.2, 0.35)), ("collinear", (0.6, 1.0, 2.0))):
        for L in (4, 6, 8):
            for g in gvals:
                for h in (0.05, 0.3):
                    occ = realspace_colpa(L, state, g, h)
                    n_rs = float(np.mean(occ))
                    spread = float(np.max(occ) - np.min(occ))
                    n_k = kspace_occ_finite(L, state, g, h)
                    diff = abs(n_rs - n_k)
                    max_diff = max(max_diff, diff)
                    max_spread = max(max_spread, spread)
                    count += 1
    print(f"36-case check ({count} cases): max |n_rs - n_k| = {max_diff:.3e}, max site spread = {max_spread:.3e}")

    # Negative control (c1): duplicate one NN bond
    occ_c1 = realspace_colpa(6, "collinear", 1.0, 0.3, duplicate_one_nn=True)
    n_c1 = float(np.mean(occ_c1))
    n_k_c1 = kspace_occ_finite(6, "collinear", 1.0, 0.3)
    print(f"Neg (c1) dup NN bond (col L=6 g=1 h=0.3): rs={n_c1:.7f}  k={n_k_c1:.7f}  diff={abs(n_c1-n_k_c1):.3e}")
    # Negative control (c2): swap kx, ky in B
    n_c2 = kspace_occ_finite(6, "collinear", 1.0, 0.3, swap_b=True)
    print(f"Neg (c2) swap B kx,ky: k_swapped={n_c2}")
    # Negative control (c3): unstable points
    for state, g in (("collinear", 0.3), ("collinear", 0.45), ("neel", 0.7)):
        try:
            realspace_colpa(4, state, g, 0.05)
            status = "UNEXPECTED_PASS"
        except np.linalg.LinAlgError:
            status = "CHOLESKY_FAILED (as expected)"
        print(f"Neg (c3) {state} g={g}: {status}")

    print("\n=== 5. Near g=1/2 cross-check ===")
    for eps in (0.01, 0.05, 0.1):
        d_n_m1 = 0.5 * (bz_avg_method1("neel", 0.5 - eps, n_gl=80) - 1.0)
        d_n_gr = delta_near_half("neel", eps, "graded")
        d_c_m1 = 0.5 * (bz_avg_method1("collinear", 0.5 + eps, n_gl=80) - 1.0)
        d_c_gr = delta_near_half("collinear", eps, "graded")
        print(f"eps={eps:.2f}: neel diff={abs(d_n_gr-d_n_m1):.2e}, col diff={abs(d_c_gr-d_c_m1):.2e}")

    print("\n=== 6. Near g=1/2 asymptotic scan (eps=1e-2 .. 1e-15) ===")
    log10_eps = np.arange(-2.0, -15.01, -0.5)
    eps_arr = 10.0 ** log10_eps
    ells = -np.log(eps_arr)
    dn = np.array([delta_near_half("neel", float(e), "graded") for e in eps_arr])
    dc = np.array([delta_near_half("collinear", float(e), "graded") for e in eps_arr])

    # Cross-check subset with quad
    max_q_n = max_q_c = 0.0
    for e in (1e-3, 1e-6, 1e-9, 1e-12):
        idx = int(np.argmin(np.abs(eps_arr - e)))
        qn = delta_near_half("neel", float(e), "quad")
        qc = delta_near_half("collinear", float(e), "quad")
        max_q_n = max(max_q_n, abs(qn - dn[idx]))
        max_q_c = max(max_q_c, abs(qc - dc[idx]))
    print(f"Max |graded - quad| on (1e-3, 1e-6, 1e-9, 1e-12): neel={max_q_n:.2e}, col={max_q_c:.2e}")

    h_step = ells[1] - ells[0]
    inv_2pi2 = 1.0 / (2.0 * math.pi ** 2)
    inv_2pi = 1.0 / (2.0 * math.pi)
    print(f"Exact: 1/(2pi^2)={inv_2pi2:.10f}, 1/(2pi)={inv_2pi:.10f}")
    print("ell    eps      neel_0.5*d2   col_d1       col_0.5*d2   neel_res             col_res")
    for i in range(1, len(ells) - 1):
        d2n = 0.5 * (dn[i + 1] - 2.0 * dn[i] + dn[i - 1]) / (h_step ** 2)
        d1c = (dc[i + 1] - dc[i - 1]) / (2.0 * h_step)
        d2c = 0.5 * (dc[i + 1] - 2.0 * dc[i] + dc[i - 1]) / (h_step ** 2)
        res_n = dn[i] - (math.log(4.0 / eps_arr[i]) ** 2 / (2.0 * math.pi ** 2) - 0.25)
        res_c = dc[i] - (math.log(4.0 / eps_arr[i]) / (2.0 * math.pi) - 0.5)
        print(f"{ells[i]:5.2f}  {eps_arr[i]:.1e}  {d2n:.8f}  {d1c:.8f}  {d2c:+.2e}   {res_n:+.3e}  {res_c:+.3e}")

    # Fits for eps <= 1e-12
    mask_small = eps_arr <= 1e-12 + 1e-20
    pn = np.polyfit(ells[mask_small], dn[mask_small], 2)
    pc = np.polyfit(ells[mask_small], dc[mask_small], 1)
    print(f"\nFit eps<=1e-12 Neel: c2={pn[0]:.6f}, c1={pn[1]:.6f}, c0={pn[2]:.6f}")
    print(f"Conjecture Neel:     c2={inv_2pi2:.6f}, c1={2*math.log(2)/math.pi**2:.6f}, c0={2*math.log(2)**2/math.pi**2 - 0.25:.6f}")
    print(f"Fit eps<=1e-12 Col:  c1={pc[0]:.6f}, c0={pc[1]:.6f}")
    print(f"Conjecture Col:      c1={inv_2pi:.6f}, c0={math.log(2)/math.pi - 0.5:.6f}")

    # Parent record range [1e-6, 1e-2]
    mask_mid = (eps_arr >= 1e-6 - 1e-12) & (eps_arr <= 1e-2 + 1e-12)
    pm = np.polyfit(ells[mask_mid], dn[mask_mid], 2)
    idx_12 = int(np.argmin(np.abs(eps_arr - 1e-12)))
    pred_12 = np.polyval(pm, ells[idx_12])
    print(f"Fit eps in [1e-6,1e-2] Neel: c2={pm[0]:.5f}, c1={pm[1]:.6f}, c0={pm[2]:.6f}, extrap_err@1e-12={abs(pred_12-dn[idx_12]):.3f}")

    # Asymptotic zero estimates for S=1/2 and S=2
    for S in (0.5, 2.0):
        eps_n_est = 4.0 * math.exp(-math.sqrt(2.0 * math.pi ** 2 * (S + 0.25)))
        eps_c_est = 4.0 * math.exp(-2.0 * math.pi * (S + 0.5))
        print(f"Asymp zero S={S}: gc1_est={0.5 - eps_n_est:.4f}, gc2_est={0.5 + eps_c_est:.4f}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
