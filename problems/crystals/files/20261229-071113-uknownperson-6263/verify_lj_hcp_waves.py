"""Independent verification script for crystals/lj-hcp-waves.

Single-threaded, pure Python + NumPy/mpmath (no FLINT, no multiprocessing,
never imports or runs any author script).
"""
from __future__ import annotations

import json
import math
import time
from collections import deque
from fractions import Fraction
import numpy as np
import mpmath as mp


def section(title: str) -> None:
    print(f"\n=== {title} ===")


def ewald_sums(c_val: mp.mpf, alpha_scale: mp.mpf = mp.mpf("1.1"), m_max: int = 16):
    """Independent Ewald summation for S_3(c), S_6(c), and c * d/dc log(S_3^2/S_6).

    Uses a different Ewald splitting parameter gamma = alpha_scale * pi from the
    author's gamma = pi so that real/reciprocal terms split differently.
    """
    gamma = alpha_scale * mp.pi
    v = mp.sqrt(3) * c_val / 2
    in_c2 = c_val * c_val

    def F_p_and_deriv(p: int, q: mp.mpf, z2: mp.mpf):
        # q^-p * Gamma(p, gamma*q) / (p-1)! = q^-p * exp(-gamma*q) * sum_{j=0}^{p-1} (gamma*q)^j / j!
        x = gamma * q
        ex = mp.exp(-x)
        term = mp.mpf(1)
        s = term
        for j in range(1, p):
            term *= x / j
            s += term
        val = ex * s / (q ** p)
        # d/dq [q^-p Gamma(p, gamma*q)/(p-1)!] = -p * q^(-p-1) * Gamma(p+1, gamma*q)/p!
        term_next = term * x / p
        s_next = s + term_next
        dval_dq = -p * ex * s_next / (q ** (p + 1))
        # D = c d/dc, D(q) = D(z^2) = 2 z^2
        return val, 2 * z2 * dval_dq

    # Real-space sum
    S3_real = S6_real = mp.mpf(0)
    D3_real = D6_real = mp.mpf(0)
    r_cut = 7
    for m1 in range(-r_cut, r_cut + 1):
        for m2 in range(-r_cut, r_cut + 1):
            for k in range(-r_cut, r_cut + 1):
                eps = k & 1
                if m1 == 0 and m2 == 0 and k == 0:
                    continue
                if eps == 0:
                    h2 = m1 * m1 + m1 * m2 + m2 * m2
                else:
                    h2 = m1 * m1 + m1 * m2 + m2 * m2 + m1 + m2 + mp.mpf(1) / 3
                z2 = (k * k * in_c2) / 4
                q = h2 + z2
                if gamma * q > 95:
                    continue
                v3, d3 = F_p_and_deriv(3, q, z2)
                v6, d6 = F_p_and_deriv(6, q, z2)
                S3_real += v3
                D3_real += d3
                S6_real += v6
                D6_real += d6

    # Reciprocal-space sum: J_p(x) = int_1^inf u^(-p+1/2) exp(-x u) du
    def J_list(x: mp.mpf):
        J = [mp.mpf(0)] * 7
        sx = mp.sqrt(x)
        J[1] = mp.sqrt(mp.pi / x) * mp.erfc(sx)
        ex = mp.exp(-x)
        for j in range(1, 6):
            J[j + 1] = 2 * (ex - x * J[j]) / (2 * j - 1)
        return J

    S3_rec = S6_rec = mp.mpf(0)
    D3_rec = D6_rec = mp.mpf(0)
    g_cut = 7
    for i in range(-g_cut, g_cut + 1):
        for j in range(-g_cut, g_cut + 1):
            ij_mod = (i + j) % 3
            cos_ij = mp.mpf(1) if ij_mod == 0 else mp.mpf(-1) / 2
            g_hor = mp.mpf(4) / 3 * (i * i - i * j + j * j)
            for k in range(-10, 11):
                if i == 0 and j == 0 and k == 0:
                    continue
                delta = (mp.pi * mp.pi / gamma) * (k * k / in_c2)
                x = (mp.pi * mp.pi / gamma) * g_hor + delta
                if x > 95:
                    continue
                w = 1 + ((-1) ** k) * cos_ij
                if w == 0:
                    continue
                J = J_list(x)
                # D(J_p / v) = (2 delta J_{p-1} - J_p) / v
                S3_rec += w * J[3]
                D3_rec += w * (2 * delta * J[2] - J[3])
                S6_rec += w * J[6]
                D6_rec += w * (2 * delta * J[5] - J[6])

    c3 = (gamma ** 3) / mp.factorial(2)
    c6 = (gamma ** 6) / mp.factorial(5)
    pref = (mp.pi / gamma) ** (mp.mpf(3) / 2) / v
    # Zero-frequency reciprocal term: 2 * int_1^inf u^(-p+1/2) du = 4 / (2p-3)
    S3 = S3_real + c3 * (pref * (mp.mpf(4) / 3 + S3_rec) - mp.mpf(1) / 3)
    D3 = D3_real + c3 * (pref * (-mp.mpf(4) / 3 + D3_rec))
    S6 = S6_real + c6 * (pref * (mp.mpf(4) / 9 + S6_rec) - mp.mpf(1) / 6)
    D6 = D6_real + c6 * (pref * (-mp.mpf(4) / 9 + D6_rec))
    lam = S3 * S3 / S6
    dlog_lam = 2 * D3 / S3 - D6 / S6
    a_opt = (S6 / S3) ** (mp.mpf(1) / 6)
    h_opt = a_opt * c_val / 2
    e_opt = -lam / 2
    return a_opt, h_opt, e_opt, lam, dlog_lam


def check_reference_and_shapes():
    section("1. Reference HCP stationary point & shape exclusion")
    mp.mp.dps = 50
    t_lo = mp.mpf("1.63276330493770863796145041")
    t_hi = t_lo + mp.mpf("1e-26")
    a1, h1, e1, lam1, dl1 = ewald_sums(t_lo, alpha_scale=mp.mpf("1.15"))
    a2, h2, e2, lam2, dl2 = ewald_sums(t_hi, alpha_scale=mp.mpf("1.15"))
    # Cross-check at t_lo with a second splitting parameter
    _, _, _, _, dl1_alt = ewald_sums(t_lo, alpha_scale=mp.mpf("0.85"))
    print(f"D log Lambda(t_-) = {mp.nstr(dl1, 12)} (alt split diff = {mp.nstr(abs(dl1 - dl1_alt), 4)})")
    print(f"D log Lambda(t_+) = {mp.nstr(dl2, 12)}")
    assert dl1 > 0 and dl2 < 0, "Expected sign change bracketing stationary point"
    print(f"a(t_-) = {mp.nstr(a1, 22)}")
    print(f"h(t_-) = {mp.nstr(h1, 22)}")
    print(f"e(t_-) = {mp.nstr(e1, 22)}")
    print(f"Lambda(t_-) = {mp.nstr(lam1, 16)} (> 17.222, < 17.224)")
    assert abs(a1 - mp.mpf("0.97127385936012007941")) < mp.mpf("1e-18")
    assert abs(h1 - mp.mpf("0.79293015830421643722")) < mp.mpf("1e-18")
    assert abs(e1 - mp.mpf("-8.6110704593713856049")) < mp.mpf("1e-18")
    assert mp.mpf("17.222") < lam1 < mp.mpf("17.224")

    # Central shape interval [1.45, 1.84]
    t_star = (t_lo + t_hi) / 2
    s_lo = abs(mp.mpf("1.45") - t_star) / (mp.mpf("1.45") + t_star)
    s_hi = abs(mp.mpf("1.84") - t_star) / (mp.mpf("1.84") + t_star)
    print(f"Central [1.45, 1.84] principal strain: lo={mp.nstr(s_lo, 8)}, hi={mp.nstr(s_hi, 8)} (both < 1/16=0.0625)")
    assert s_lo < mp.mpf(1) / 16 and s_hi < mp.mpf(1) / 16

    # Exterior spot-check via independent Ewald at c=0.5, 1.0, 1.44, 1.85, 2.5
    for c_test in ["0.5", "1.0", "1.45", "1.84", "2.5"]:
        _, _, _, lam_t, _ = ewald_sums(mp.mpf(c_test), alpha_scale=mp.mpf("1.1"))
        print(f"  exterior/boundary c={c_test}: Lambda={mp.nstr(lam_t, 10)}")
        if c_test in ("0.5", "1.0", "2.5"):
            assert lam_t < mp.mpf("17.222")
    return float(a1), float(h1), float(e1)


def tri_dist(u: int, w: int) -> int:
    return max(abs(u), abs(w), abs(u + w))


def closed_form_len(m1: int, m2: int, k: int) -> int:
    eps = k & 1
    if eps == 0:
        b0 = tri_dist(m1, m2)
    else:
        b0 = min(tri_dist(m1, m2), tri_dist(m1 + 1, m2), tri_dist(m1, m2 + 1))
    return abs(k) + max(0, b0 - (abs(k) // 2))


def enumerate_bonds(a: float, h: float, R: float = 16.0):
    section("2. Bond enumeration, BFS graph distance, and tail constants")
    # Enumerate integer lattice vectors (m1, m2, k) with |X| <= R
    R2 = R * R
    bonds = []
    # For safety margin, search slightly wider
    for k in range(-22, 23):
        eps = k & 1
        z = h * k
        if z * z > R2 + 1e-6:
            continue
        for m1 in range(-22, 23):
            for m2 in range(-22, 23):
                if m1 == 0 and m2 == 0 and k == 0:
                    continue
                i = 2 * m1 + m2 + eps
                j = 3 * m2 + eps
                x = a * i / 2.0
                y = a * math.sqrt(3.0) * j / 6.0
                q = x * x + y * y + z * z
                if q <= R2:
                    bonds.append((m1, m2, k, eps, i, j, x, y, z, q, math.sqrt(q)))

    n_bonds = len(bonds)
    nn_in = sum(1 for b in bonds if b[10] < 1.1 and b[3] == 0)
    nn_out = sum(1 for b in bonds if b[10] < 1.1 and b[3] == 1)
    nn_r = [b[10] for b in bonds if b[10] < 1.1]
    non_nn_min = min(b[10] for b in bonds if b[10] >= 1.1)
    print(f"Bonds within R={R}: {n_bonds} (expected 26606)")
    print(f"NN counts: in-plane={nn_in}, out-of-plane={nn_out}, r in [{min(nn_r):.10f}, {max(nn_r):.10f}], next={non_nn_min:.10f}")
    assert n_bonds == 26606 and nn_in == 6 and nn_out == 6
    assert 0.97 < min(nn_r) and max(nn_r) < 0.972 and non_nn_min > 1.37

    # Independent BFS on nearest-neighbor graph using (i, j, k) parity offsets
    in_plane = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (-1, 1, 0), (1, -1, 0)]
    up_from_A = [(0, 0, 1), (-1, 0, 1), (0, -1, 1)]
    dn_from_A = [(0, 0, -1), (-1, 0, -1), (0, -1, -1)]
    up_from_B = [(0, 0, 1), (1, 0, 1), (0, 1, 1)]
    dn_from_B = [(0, 0, -1), (1, 0, -1), (0, 1, -1)]

    # Build BFS up to 24 steps
    dist = {(0, 0, 0): 0}
    dq = deque([(0, 0, 0)])
    max_steps = 24
    while dq:
        u, v, k = dq.popleft()
        d0 = dist[(u, v, k)]
        if d0 == max_steps:
            continue
        steps = in_plane + (up_from_A + dn_from_A if (k & 1) == 0 else up_from_B + dn_from_B)
        for du, dv, dk in steps:
            nxt = (u + du, v + dv, k + dk)
            if nxt not in dist:
                dist[nxt] = d0 + 1
                dq.append(nxt)

    max_rho_ratio = 0.0
    mismatches = 0
    for b in bonds:
        m1, m2, k, eps, i, j, x, y, z, q, r = b
        L_bfs = dist[(m1, m2, k)]
        L_cf = closed_form_len(m1, m2, k)
        if L_bfs != L_cf:
            mismatches += 1
        if r >= 1.1:
            max_rho_ratio = max(max_rho_ratio, 0.972 * L_bfs / r)
    print(f"BFS vs closed-form mismatches: {mismatches}; max non-NN 0.972*L_X/r = {max_rho_ratio:.10f} (< 1.42)")
    assert mismatches == 0 and max_rho_ratio < 1.42

    # Infinite tail constants (Section 5)
    b1 = 0.48
    L6 = 3.0 / (b1 ** 3 * 3.0 * (R - b1) ** 3)
    L8 = 3.0 / (b1 ** 3 * 5.0 * (R - b1) ** 5)
    L12 = 3.0 / (b1 ** 3 * 9.0 * (R - b1) ** 9)
    C12_fin = sum(b[9] ** -6 for b in bonds)
    print(f"C12 finite + tail = {C12_fin + L12:.12f} (< 17.224)")
    assert C12_fin + L12 < 17.224

    theta = 0.18
    C_nl = 2.0 * ((1.0 - theta) ** -6 - 1.0 - 6.0 * theta) / (theta * theta)
    t_nl_1 = 21.0 * C_nl * L6 / 120.0
    t_nl_2 = 42.0 * C_nl * L8
    C_harm = 42.0
    t_h_1 = 21.0 * C_harm * L6 / 120.0
    t_h_2 = 42.0 * C_harm * L8
    print(f"Nonlinear C={C_nl:.10f}, tail=({t_nl_1:.12f}, {t_nl_2:.12f}) vs bounds (0.03161, 0.01890)")
    print(f"Harmonic  C={C_harm:.10f}, tail=({t_h_1:.12f}, {t_h_2:.12f}) vs bounds (0.01778, 0.01063)")
    assert t_nl_1 < 0.03161 and t_nl_2 < 0.01890
    assert t_h_1 < 0.01778 and t_h_2 < 0.01063
    assert max(t_nl_1, t_nl_2) < 0.1 and max(t_h_1, t_h_2) < 0.018  # each coeff < b_*
    return bonds, dist


def D_n(n: int, q: float, y: float) -> float:
    return sum((n + 1 - j) / (q ** (n + 2 - j) * y ** j) for j in range(1, n + 1))


def K_fn(q: float, y: float) -> float:
    return D_n(6, q, y) - 2.0 * D_n(3, q, y)


def P_n(n: int, z: float) -> float:
    return sum(j * (n + 1 - j) * z ** (j - 1) for j in range(1, n + 1))


def bond_gk(q: float, is_nn: bool, mode: str, rho: float = 0.0, beta: float = 0.0):
    w_p = -6.0 * q ** -7 + 6.0 * q ** -4
    K0 = 21.0 * q ** -8 - 12.0 * q ** -5
    if mode == "harmonic":
        return w_p, K0
    if is_nn:
        k = (1.0 + rho / 2.0) ** 2 * K_fn(q, q * (1.0 + rho) ** 2)
    else:
        k = (1.0 - rho / 2.0) ** 2 * K_fn(q, q * (1.0 - rho) ** 2)
    mu = k * K0 / (K0 - k)
    g = w_p - mu * beta * beta * q
    return g, k


def check_single_bond_and_controls(a: float, h: float, bonds, dist):
    section("3. Single-bond supports, negative controls & exact Section 7 free-scale proof")
    # Check side conditions on all 26,606 bonds for fixed and expanded
    for branch, nn_rb, non_rb in [
        ("fixed", (0.125, 0.125), None),
        ("expanded", (0.14, 0.05), (0.08, 0.17)),
    ]:
        ok_all = True
        min_mono = float("inf")
        for b in bonds:
            m1, m2, k, eps, i, j, x, y, z, q, r = b
            is_nn = r < 1.1
            if is_nn:
                rho, beta = nn_rb
                g, kk = bond_gk(q, True, branch, rho, beta)
                K0 = 21.0 * q ** -8 - 12.0 * q ** -5
                assert 0 < kk < K0
                assert 4.0 * (q * (1.0 + rho) ** 2) ** 3 < 13.0
            else:
                if branch == "fixed":
                    rho = beta = 0.972 * dist[(m1, m2, k)] * 0.125 / r
                else:
                    rho, beta = non_rb
                g, kk = bond_gk(q, False, branch, rho, beta)
                K0 = 21.0 * q ** -8 - 12.0 * q ** -5
                assert kk < K0 < 0
                assert 5.0 * q ** 3 > 14.0
                assert 4.0 * (q * (1.0 - rho) ** 2) ** 3 > 7.0
                zz = 1.0 / (1.0 - rho)
                ratio = 2.0 * q ** 3 * P_n(6, zz) / P_n(12, zz)
                min_mono = min(min_mono, ratio)
                if ratio <= 1.0:
                    ok_all = False
        print(f"Branch {branch}: all 26,606 bonds pass side conditions = {ok_all}, min far monotonicity ratio = {min_mono:.10f} (> 1)")
        assert ok_all and min_mono > 1.0

    # Negative control: d=0.13 on (-1,-1,1), L_X = 2
    q_13 = 4.0 * a * a / 3.0 + h * h
    rho_13 = 2.0 * 0.972 * 0.13 / math.sqrt(q_13)
    z_13 = 1.0 / (1.0 - rho_13)
    ratio_13 = 2.0 * (q_13 ** 3) * P_n(6, z_13) / P_n(12, z_13)
    print(f"Negative control d=0.13 far monotonicity ratio = {ratio_13:.10f} (< 1)")
    assert ratio_13 < 1.0

    # Exact Fraction proof of Section 7: 0.935 < mu_* < 1.07
    d = Fraction(1, 16)
    D = Fraction(142, 100) * d
    p6 = Fraction(18, 100)
    p12 = Fraction(25, 1000)
    T = d + p12 * (D - d)

    def check_p_bounds():
        assert 1 - 12 * Fraction(1000, 972) ** 6 / Fraction(17224, 1000) < p6
        assert 1 - 12 * Fraction(1000, 972) ** 12 / Fraction(17224, 1000) < p12

    check_p_bounds()

    def secant(j: int, r: Fraction):
        fp = (1 + r) ** (-j)
        fm = (1 - r) ** (-j)
        slope = (fp - fm) / (2 * r)
        intercept = (fp + fm) / 2
        return intercept, slope

    def U_coeffs(j: int, pj: Fraction):
        a_d, b_d = secant(j, d)
        a_D, b_D = secant(j, D)
        diff_p = (a_D + b_D * D) - (a_d + b_d * D)
        diff_m = (a_D - b_D * D) - (a_d - b_d * D)
        add = max(Fraction(0), diff_p, diff_m)
        return a_d + pj * add, b_d

    def L_params(j: int, pj: Fraction):
        # L_j(m) = (c + 2m)^(-j/2)
        c = 1 + d * d + pj * (D * D - d * d)
        return c

    def max_ratio_Uj_over_L(j: int):
        # Maximize (a0 + b0 m) * (c + 2m)^k on [-T, T], k = (18 - j)//2
        a0, b0 = U_coeffs(j, p6 if j == 6 else p12)
        c = L_params(18 - j, p12 if j == 6 else p6)
        k = (18 - j) // 2
        assert c > 2 * T and b0 < 0
        pts = [-T, T]
        m_star = -(b0 * c + 2 * k * a0) / (2 * b0 * (k + 1))
        if -T < m_star < T:
            pts.append(m_star)
        vals = [(a0 + b0 * m) * (c + 2 * m) ** k for m in pts]
        return max(vals), m_star

    r_lo, m_lo = max_ratio_Uj_over_L(6)
    r_hi, m_hi = max_ratio_Uj_over_L(12)
    b_lo = Fraction(935, 1000) ** 6 * r_lo
    b_hi = r_hi / Fraction(107, 100) ** 6
    print(f"Section 7 exact Fraction: 0.935^6 * max(U6/L12) = {float(b_lo):.10f} (< 1)")
    print(f"Section 7 exact Fraction: max(U12/L6) / 1.07^6 = {float(b_hi):.10f} (< 1)")
    assert b_lo < 1 and b_hi < 1

    # Check expanded subcase 1.05 < mu_* < 1.07
    mu_lo, mu_hi = Fraction(105, 100), Fraction(107, 100)
    assert (mu_hi - 1) + mu_hi * d < Fraction(14, 100)
    assert (mu_hi * d) ** 2 - (mu_lo - 1) ** 2 < Fraction(5, 100) ** 2
    assert mu_hi * (1 + D) - 1 < Fraction(17, 100)
    assert mu_lo * (1 - D) - 1 > Fraction(-8, 100)
    assert (Fraction(105, 100) - 1) + Fraction(105, 100) * d < Fraction(1, 8)
    print("Section 7 subcases (<=1.05 -> fixed, 1.05..1.07 -> expanded): PASS")


def build_M_bonds(bonds, dist, branch: str):
    if branch == "fixed":
        c0, bstar, tau = 0.1, 0.1, 1.8
    elif branch == "expanded":
        c0, bstar, tau = 0.1, 0.1, 1.8
    elif branch == "harmonic":
        c0, bstar, tau = 5.46, 0.018, 10.34
    else:
        raise ValueError(branch)

    n = len(bonds)
    X = np.zeros((n, 3), dtype=np.float64)
    eps = np.zeros(n, dtype=np.int8)
    g_arr = np.zeros(n, dtype=np.float64)
    k_arr = np.zeros(n, dtype=np.float64)
    is_nn_arr = np.zeros(n, dtype=bool)
    r2_arr = np.zeros(n, dtype=np.float64)
    op_norm_arr = np.zeros(n, dtype=np.float64)

    for idx, b in enumerate(bonds):
        m1, m2, k, ep, i, j, x, y, z, q, r = b
        is_nn = r < 1.1
        if branch == "harmonic":
            g, kk = bond_gk(q, is_nn, "harmonic")
        elif branch == "fixed":
            rho = 0.125 if is_nn else 0.972 * dist[(m1, m2, k)] * 0.125 / r
            g, kk = bond_gk(q, is_nn, "fixed", rho, rho)
        else:
            rho, beta = (0.14, 0.05) if is_nn else (0.08, 0.17)
            g, kk = bond_gk(q, is_nn, "expanded", rho, beta)
        g_eff = g - (c0 if is_nn else 0.0)
        X[idx] = (x, y, z)
        eps[idx] = ep
        g_arr[idx] = g_eff
        k_arr[idx] = kk
        is_nn_arr[idx] = is_nn
        r2_arr[idx] = q
        op_norm_arr[idx] = max(abs(g_eff), abs(g_eff + 4.0 * kk * q))

    # Build per-bond symmetric 3x3 matrix M_X = g_eff I + 4 k X X^T
    M = np.einsum("n,ij->nij", g_arr, np.eye(3)) + (4.0 * k_arr)[:, None, None] * np.einsum("ni,nj->nij", X, X)
    # Build |M_X| for interpolation bound
    M_abs = (
        np.einsum("n,ij->nij", np.abs(g_arr), np.eye(3))
        + ((np.abs(g_arr + 4.0 * k_arr * r2_arr) - np.abs(g_arr)) / r2_arr)[:, None, None]
        * np.einsum("ni,nj->nij", X, X)
    )
    W2 = np.einsum("n,nij->ij", r2_arr, M_abs)
    r_arr = np.sqrt(r2_arr)
    m2 = float(np.sum(op_norm_arr * r2_arr))
    m3 = float(np.sum(op_norm_arr * r2_arr * r_arr))
    m4 = float(np.sum(op_norm_arr * r2_arr * r2_arr))
    return dict(c0=c0, bstar=bstar, tau=tau, X=X, eps=eps, g=g_arr, k=k_arr,
                is_nn=is_nn_arr, M=M, W2=W2, m2=m2, m3=m3, m4=m4,
                T=np.sum(M, axis=0))


def K_matrix_12(data):
    """Build 12x12 matrix of K(F, o) = 0.5 sum (F X + 2 eps o)^T M_X (F X + 2 eps o)."""
    X = data["X"]
    eps = data["eps"].astype(np.float64)
    M = data["M"]
    K12 = np.zeros((12, 12), dtype=np.float64)
    # Build feature vector for each bond? Better vectorized:
    # For F_{ab} (index 3a+b): F X has component a = sum_b F_{ab} X_b.
    # For o_a (index 9+a): 2 eps o_a.
    XX = np.einsum("nij,nk,nl->ikjl", M, X, X)  # M_ia_jb = sum M_{ij} X_k X_l
    K12[:9, :9] = 0.5 * XX.reshape(9, 9)
    # Cross F_{ik} and o_j: v^T K12 v counts 2 * F_ik * K_Fo * o_j = 2 * sum eps M_{ij} X_k F_ik o_j
    Xo = 1.0 * np.einsum("n,nij,nk->ikj", eps, M, X).reshape(9, 3)
    K12[:9, 9:] = Xo
    K12[9:, :9] = Xo.T
    # o_i, o_j: 0.5 * 4 sum eps M_{ij} = 2 sum eps M_{ij}
    K12[9:, 9:] = 2.0 * np.einsum("n,nij->ij", eps, M)
    return K12


def rank_one_correction(tau: float):
    """Matrix C12 such that v^T C12 v = tau * ((tr F)^2 - tr(F^2))."""
    C = np.zeros((12, 12), dtype=np.float64)
    # (tr F)^2 = sum_i F_ii^2 + 2 sum_{i<j} F_ii F_jj
    # tr(F^2)  = sum_i F_ii^2 + 2 sum_{i<j} F_ij F_ji
    # diff     = 2 sum_{i<j} (F_ii F_jj - F_ij F_ji)
    for i in range(3):
        for j in range(i + 1, 3):
            ii = 3 * i + i
            jj = 3 * j + j
            ij = 3 * i + j
            ji = 3 * j + i
            C[ii, jj] += tau
            C[jj, ii] += tau
            C[ij, ji] -= tau
            C[ji, ij] -= tau
    return C


def H_of_p(data, p: np.ndarray):
    phi = data["X"] @ p
    c = np.cos(phi)
    s = np.sin(phi)
    ep = data["eps"].astype(np.float64)
    M = data["M"]
    H00 = np.einsum("n,nij->ij", 1.0 - c, M)
    H01 = np.einsum("n,nij->ij", ep * s, M)
    H11 = np.einsum("n,nij->ij", 1.0 + (2.0 * ep - 1.0) * c, M)
    H = np.zeros((6, 6), dtype=np.float64)
    H[:3, :3] = H00
    H[:3, 3:] = H01
    H[3:, :3] = H01
    H[3:, 3:] = H11
    return H


def D_of_p(data, p: np.ndarray):
    b = data["bstar"]
    D = H_of_p(data, p)
    p2 = float(np.dot(p, p))
    D[:3, :3] -= b * p2 * np.eye(3)
    D[3:, 3:] -= b * np.eye(3)
    return D


def check_origin_moments_and_controls(a: float, h: float, bonds, dist):
    section("4. Origin 9D/12D, moments, W2, shear upper bound & negative controls")
    results = {}
    for branch, J in [("fixed", 25.0), ("expanded", 25.0), ("harmonic", 41.0)]:
        d = build_M_bonds(bonds, dist, branch)
        results[branch] = d
        print(f"[{branch}] moments m2={d['m2']:.6f}, m3={d['m3']:.6f}, m4={d['m4']:.6f}")
        print(f"[{branch}] W2 diag = {np.diag(d['W2'])}, max eig(W2) = {np.linalg.eigvalsh(d['W2'])[-1]:.6f} (< 8*J={8*J})")
        assert d["m2"] < 800 and d["m3"] < 900 and d["m4"] < 1200
        assert np.linalg.eigvalsh(d["W2"])[-1] < 8.0 * J

        K12 = K_matrix_12(d)
        C12 = rank_one_correction(d["tau"])
        lam12 = float(np.linalg.eigvalsh(K12 + C12)[0])
        # 9D symmetric strain + o subspace
        P9 = np.zeros((12, 9), dtype=np.float64)
        # 6 symmetric basis: (0,0), (1,1), (2,2), (0,1)+(1,0), (0,2)+(2,0), (1,2)+(2,1)
        P9[0, 0] = 1.0; P9[4, 1] = 1.0; P9[8, 2] = 1.0
        P9[1, 3] = P9[3, 3] = 1.0 / math.sqrt(2)
        P9[2, 4] = P9[6, 4] = 1.0 / math.sqrt(2)
        P9[5, 5] = P9[7, 5] = 1.0 / math.sqrt(2)
        P9[9, 6] = P9[10, 7] = P9[11, 8] = 1.0
        lam9 = float(np.linalg.eigvalsh(P9.T @ K12 @ P9)[0])
        print(f"[{branch}] min eig 9D={lam9:.6f}, 12D+corr={lam12:.6f} (need > {d['bstar'] + 0.01})")
        assert lam9 > d["bstar"] + 0.01 and lam12 > d["bstar"] + 0.01

    # Negative controls on fixed
    df = results["fixed"]
    K12f = K_matrix_12(df)
    v_skew = np.zeros(12)
    v_skew[1] = 1.0; v_skew[3] = -1.0  # F_12=1, F_21=-1
    skew_val = float(v_skew @ K12f @ v_skew)
    print(f"Negative control skew direction = {skew_val:.10f} (author: -2.32686482338)")
    assert abs(skew_val - (-2.32686482338)) < 1e-6

    # Old 12% shear support without (1 + rho/2)^2
    n = len(bonds)
    val_old = 0.0
    for b in bonds:
        m1, m2, k, ep, i, j, x, y, z, q, r = b
        is_nn = r < 1.1
        rho = 0.12 if is_nn else 0.972 * dist[(m1, m2, k)] * 0.12 / r
        w_p = -6.0 * q ** -7 + 6.0 * q ** -4
        K0 = 21.0 * q ** -8 - 12.0 * q ** -5
        if is_nn:
            kk = K_fn(q, q * (1.0 + rho) ** 2)  # old: missing (1 + rho/2)^2
        else:
            kk = (1.0 - rho / 2.0) ** 2 * K_fn(q, q * (1.0 - rho) ** 2)
        mu = kk * K0 / (K0 - kk)
        g = w_p - mu * rho * rho * q
        # v = (-ep, x, 0)
        vx, vy, vz = -float(ep), x, 0.0
        v2 = vx * vx + vy * vy + vz * vz
        Xv = x * vx + y * vy + z * vz
        val_old += 0.5 * (g * v2 + 4.0 * kk * Xv * Xv)
    print(f"Negative control old 12% shear = {val_old:.10f} (author: -0.087549428777)")
    assert abs(val_old - (-0.087549428777)) < 1e-6

    # Unrestricted gradient at p=(4,2,2), o=(1,-2,0), F=[[3,-2,-1],[-1,-2,2],[-2,3,0]]
    M0 = df["M"].copy()
    for idx in range(len(bonds)):
        if df["is_nn"][idx]:
            M0[idx] += 0.1 * np.eye(3)
    p_uc = np.array([4.0, 2.0, 2.0])
    o_uc = np.array([1.0, -2.0, 0.0])
    F_uc = np.array([[3.0, -2.0, -1.0], [-1.0, -2.0, 2.0], [-2.0, 3.0, 0.0]])
    t_uc = 0.5 * (df["X"] @ p_uc)
    sinc_t = np.where(np.abs(t_uc) < 1e-12, 1.0, np.sin(t_uc) / t_uc)
    v_uc = sinc_t[:, None] * (df["X"] @ F_uc.T) + (2.0 * df["eps"] * np.cos(t_uc))[:, None] * o_uc
    ep_inv = (1.0 - df["eps"])
    tr_term = 1.8 * ((np.trace(F_uc)) ** 2 - np.trace(F_uc @ F_uc))
    q_uc = tr_term + 0.5 * (
        np.einsum("ni,nij,nj->", v_uc, M0, v_uc)
        + 4.0 * float(np.sum(ep_inv * (np.sin(t_uc) ** 2) * np.einsum("i,nij,j->n", o_uc, M0, o_uc)))
    )
    print(f"Negative control unrestricted gradient at (4,2,2) = {q_uc:.9f} (author: -48.572936333)")
    assert abs(q_uc - (-48.572936333)) < 1e-5

    # Coarse grid negative control: fixed at p=(0, 1/64, 0), 12 div at depth 7 (delta=1/384), U=e_x, o=-e_x/128
    p_cg = np.array([0.0, 1.0 / 64.0, 0.0])
    D_cg = D_of_p(df, p_cg) - 25.0 * (1.0 / 384.0) ** 2 * np.eye(6)
    v_cg = np.array([1.0, 0.0, 0.0, -1.0 / 128.0, 0.0, 0.0])
    cg_val = float(v_cg @ D_cg @ v_cg)
    print(f"Negative control coarse grid (12 div) = {cg_val:.10e} (author: -1.00854253e-5)")
    assert abs(cg_val - (-1.00854253e-5)) < 1e-9

    # Harmonic shear trial upper bound (Section 6)
    dh = results["harmonic"]
    K12h = K_matrix_12(dh)
    v_tr = np.zeros(12)
    v_tr[3] = 1.0     # F_21 = 1 -> e_y e_x^T
    v_tr[9] = -0.56   # o_0 = -0.56 e_x
    num = float(v_tr @ K12h @ v_tr) + 0.018 * (1.0 + 0.56 ** 2) / 7.0
    den = 2.0 * a * a + 12.0 * 0.56 ** 2
    gamma_ub = 5.46 + num / den
    print(f"Harmonic shear trial upper bound on gamma = {gamma_ub:.11f} (author: 5.46992741678 < 5.47)")
    assert abs(gamma_ub - 5.46992741678) < 1e-9 and gamma_ub < 5.47

    # Reciprocal-box tail-deduction counterexample K = (0, 0, pi/h)
    K_rec = np.array([0.0, 0.0, math.pi / h])
    HK = H_of_p(dh, K_rec)
    DK = D_of_p(dh, K_rec)
    o_vec = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    print(f"Out-of-box counterexample K=(0,0,pi/h): H[0,o]={float(o_vec@HK@o_vec):.3e}, D[0,o]={float(o_vec@DK@o_vec):.6f} (< 0)")
    assert abs(o_vec @ HK @ o_vec) < 1e-12 and (o_vec @ DK @ o_vec) < -0.017

    return results


def check_wavevector_spot_grid(data_map):
    section("5. Independent wavevector spot-grid checks (non-exhaustive)")
    rng = np.random.default_rng(20261229)
    for branch, n_g, J in [("fixed", 14, 25.0), ("expanded", 14, 25.0), ("harmonic", 80, 41.0)]:
        d = data_map[branch]
        min_eig_all = float("inf")
        min_p = None
        min_margin = float("inf")
        # Sample critical axes, faces, corners, random points across all 11 shells
        pts = []
        for depth in range(11):
            s = 4.0 / (2 ** depth)
            delta = s / n_g
            z_max = min(s, 2.0)
            # Axis points and low-p_z shear points
            for p_vec in [
                (s, 0.0, 0.0), (0.0, s, 0.0), (s / 2, 0.0, 0.0), (0.0, s / 2, 0.0),
                (s, s / 8, 0.0), (s, s, 0.0), (s, s, z_max), (s / 2, s / 2, z_max / 2),
                (0.0, s, z_max / 10), (s, 0.0, z_max / 10),
            ]:
                pts.append((np.array(p_vec), delta))
            # Random points in shell
            for _ in range(12):
                p_vec = rng.uniform(0.0, s, size=3)
                p_vec[2] = min(p_vec[2], 2.0)
                if np.max(p_vec) < s / 2:
                    p_vec[rng.integers(0, 3)] = rng.uniform(s / 2, s)
                pts.append((p_vec, delta))
        for p_vec, delta in pts:
            Dp = D_of_p(d, p_vec)
            ev = float(np.linalg.eigvalsh(Dp)[0])
            margin = ev - J * delta * delta
            if ev < min_eig_all:
                min_eig_all = ev
                min_p = p_vec
            if margin < min_margin:
                min_margin = margin
        print(f"[{branch}] {len(pts)} sampled wavevectors across 11 shells: min eig(D)={min_eig_all:.6e} at {np.round(min_p,5)}, min(eig - J*delta^2)={min_margin:.6e}")
        assert min_eig_all > 0


def check_free_boundary_constants(a: float, h: float):
    section("6. Section 8 free-boundary constants & N=81 counterexample")
    d = 0.05
    # Horizontal frame identity: e1, e2, e2-e1
    vecs = [np.array([1.0, 0.0]), np.array([0.5, math.sqrt(3) / 2]), np.array([-0.5, math.sqrt(3) / 2])]
    S = sum(np.outer(v, v) for v in vecs)
    assert np.allclose(S, 1.5 * np.eye(2))
    vert_ratio = 0.972 / h
    cos_theta_lb = 1.0 - 2.0 * (2.0 + 1.25 ** 2) * d * d
    rot_factor = math.sqrt((2.0 + 1.25 ** 2) / (1.0 + cos_theta_lb))
    aligned_dev = (1.0 + rot_factor) * d
    print(f"0.972/h = {vert_ratio:.6f} (< 1.25), cos(theta) >= {cos_theta_lb:.6f} (> 0.98)")
    print(f"rot_factor = {rot_factor:.6f} (< 1.5), aligned dev <= {aligned_dev:.6f} (<= 0.125 = 1/8)")
    assert vert_ratio < 1.25 and cos_theta_lb > 0.98 and rot_factor < 1.5 and aligned_dev < 0.125

    # N=81 counterexample
    max_slope = math.sin(math.pi / 80.0)
    cut_dev = 0.5 / a
    print(f"N=81 counterexample: max edge diff = {max_slope:.6f} (< 0.05*a={0.05*a:.6f}), truncated rel dev = {cut_dev:.6f} (> 0.5 > 1/8)")
    assert max_slope < 0.05 * a and cut_dev > 0.5


def check_example_json(a_ref: float, h_ref: float, bonds):
    section("7. Independent check of 14-atom oblique supercell example.json")
    path = "problems/crystals/files/lj-hcp-waves/example.json"
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    cell = np.array([[float(Fraction(x)) for x in row] for row in data["cell"]], dtype=np.float64)
    atoms_frac = np.array([[float(Fraction(x)) for x in row] for row in data["atoms"]], dtype=np.float64)
    atoms_cart = atoms_frac @ cell
    n_atoms = len(atoms_frac)
    print(f"Loaded example.json: {n_atoms} atoms, cell vol = {abs(np.linalg.det(cell)):.8f}")
    assert n_atoms == 14

    # Primitive deformed cell and displacements
    a_def, h_def = 0.979, 0.795
    # Verify supercell basis rows match (-2,1,0),(-1,-1,1),(1,0,2) in primitive basis
    P_def = np.array([[0.979, 0.0, 0.0], [0.4895, 0.837, 0.0], [0.0, 0.0, 1.59]], dtype=np.float64)
    # Wait: author uses row basis with b_y = 0.837 (notice 0.979*sqrt(3)/2 = 0.84784!)
    M_int = np.array([[-2, 1, 0], [-1, -1, 1], [1, 0, 2]], dtype=int)
    assert int(round(np.linalg.det(M_int))) == 7
    assert np.allclose(M_int @ P_def, cell, atol=1e-12)

    # Reconstruct exact displacements u_{r,s} and match every atom in example.json
    P_def_inv = np.linalg.inv(P_def)
    cell_inv = np.linalg.inv(cell)
    b_prim = np.array([1.0 / 3.0, 1.0 / 3.0, 0.5])
    u_rs = {}
    matched = 0
    for r in range(7):
        for s in range(2):
            u = np.array([((r + 2 * s) % 7 - 3) / 250.0,
                          ((2 * r + s) % 7 - 3) / 250.0,
                          ((3 * r + 4 * s) % 7 - 3) / 250.0])
            u_rs[(r, s)] = u
            prim_pos = (np.array([r, 0.0, 0.0]) + s * b_prim) @ P_def + u
            frac = (prim_pos @ cell_inv) % 1.0
            dists = np.linalg.norm(((atoms_frac - frac + 0.5) % 1.0) - 0.5, axis=1)
            if np.min(dists) < 1e-11:
                matched += 1
    print(f"Matched reconstructed atoms to example.json: {matched}/14")
    assert matched == 14

    # Compute exact NN relative vector changes & min_lambda G(lambda Y) / 10
    P_ref = np.array([
        [a_ref, 0.0, 0.0],
        [a_ref / 2.0, a_ref * math.sqrt(3) / 2.0, 0.0],
        [0.0, 0.0, 2.0 * h_ref],
    ])
    nn_steps_A = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(-1,1,0),(1,-1,0),
                  (0,0,1),(-1,0,1),(0,-1,1),(0,0,-1),(-1,0,-1),(0,-1,-1)]
    nn_steps_B = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(-1,1,0),(1,-1,0),
                  (0,0,1),(1,0,1),(0,1,1),(0,0,-1),(1,0,-1),(0,1,-1)]

    sum_X2 = sum_XZ = sum_Z2 = 0.0
    max_rel = 0.0
    edges = 0
    for r in range(7):
        for s in range(2):
            steps = nn_steps_A if s == 0 else nn_steps_B
            for dm1, dm2, dk in steps:
                eps = dk & 1
                s2 = (s + eps) & 1
                dl3 = (dk - eps) // 2 if s == 0 else (dk + eps) // 2
                r2 = (r + dm1 + 2 * dm2 + 3 * dl3) % 7
                if s == 0:
                    X = (dm1 * P_ref[0] + dm2 * P_ref[1] + eps * (P_ref[0] + P_ref[1]) / 3.0
                         + dk * np.array([0.0, 0.0, h_ref]))
                    X_def = (dm1 * P_def[0] + dm2 * P_def[1] + eps * (P_def[0] + P_def[1]) / 3.0
                             + dk * np.array([0.0, 0.0, 0.795]))
                else:
                    X = (dm1 * P_ref[0] + dm2 * P_ref[1] - eps * (P_ref[0] + P_ref[1]) / 3.0
                         + dk * np.array([0.0, 0.0, h_ref]))
                    X_def = (dm1 * P_def[0] + dm2 * P_def[1] - eps * (P_def[0] + P_def[1]) / 3.0
                             + dk * np.array([0.0, 0.0, 0.795]))
                Z = X_def + (u_rs[(r2, s2)] - u_rs[(r, s)])
                rel = np.linalg.norm(Z - X) / np.linalg.norm(X)
                max_rel = max(max_rel, rel)
                sum_X2 += float(np.dot(X, X))
                sum_XZ += float(np.dot(X, Z))
                sum_Z2 += float(np.dot(Z, Z))
                edges += 1
    g_min_tenth = (sum_X2 - (sum_XZ ** 2) / sum_Z2) / 280.0
    print(f"Directed NN edges={edges}, max |Z-X|/|X|={max_rel:.11f} (author: 0.0413816278971 <= 1/16)")
    print(f"0.1 * min_lambda G(lambda Y) = {g_min_tenth:.15f} (author: 0.000264298417832)")
    assert edges == 168 and abs(max_rel - 0.0413816278971) < 1e-10
    assert abs(g_min_tenth - 0.000264298417832) < 1e-12

    # Direct pairwise vs 7-mode Fourier harmonic coefficient for r <= 16 (original & phase-flipped)
    S_diag = np.diag(np.array([0.979 / a_ref - 1.0,
                               0.837 / (a_ref * math.sqrt(3) / 2.0) - 1.0,
                               0.795 / h_ref - 1.0]))
    # Build reference bonds with (i, j, k, eps, X, g_h, k_h)
    Xb = np.array([[b[6], b[7], b[8]] for b in bonds], dtype=np.float64)
    qb = np.array([b[9] for b in bonds], dtype=np.float64)
    epsb = np.array([b[3] for b in bonds], dtype=np.int8)
    ib = np.array([b[4] for b in bonds], dtype=np.int32)
    jb = np.array([b[5] for b in bonds], dtype=np.int32)
    kb = np.array([b[2] for b in bonds], dtype=np.int32)
    g_h = -6.0 * qb ** -7 + 6.0 * qb ** -4
    k_h = 21.0 * qb ** -8 - 12.0 * qb ** -5
    is_nn_b = np.sqrt(qb) < 1.1
    M_h = (np.einsum("n,ij->nij", g_h, np.eye(3))
           + (4.0 * k_h)[:, None, None] * np.einsum("ni,nj->nij", Xb, Xb))
    M_nn_sum = np.einsum("n,nij->ij", is_nn_b.astype(float), np.einsum("n,ij->nij", np.ones(len(bonds)), np.eye(3)))

    def compute_Q_and_G(flip: bool):
        u_arr = np.zeros((2, 7, 3), dtype=np.float64)
        for r in range(7):
            for s in range(2):
                u_arr[s, r] = u_rs[((r + 5 * s) % 7 if flip else r), s]
        # Direct pairwise sum over all 14 starting atoms (vectorized)
        Q_dir = 0.0
        G_dir = 0.0
        m1b = np.array([b[0] for b in bonds], dtype=np.int32)
        m2b = np.array([b[1] for b in bonds], dtype=np.int32)
        # For A->B (s=0): dl3 = (k - eps)//2; for B->A (s=1): bond vector is -X, so -m1, -m2, -k -> dl3 = (-k + eps)//2
        dr_A = (m1b + 2 * m2b + 3 * ((kb - epsb) // 2)) % 7
        dr_B = (-m1b - 2 * m2b + 3 * ((-kb + epsb) // 2)) % 7
        SX = Xb @ S_diag.T
        for r in range(7):
            for s in range(2):
                dr_arr = dr_A if s == 0 else dr_B
                s2_arr = (s + epsb) & 1
                u0 = u_arr[s, r]
                u1 = u_arr[s2_arr, (r + dr_arr) % 7]
                v = (SX if s == 0 else -SX) + (u1 - u0)
                Q_dir += 0.5 * float(np.sum(g_h * np.sum(v * v, axis=1) + 4.0 * k_h * (np.sum(Xb * v, axis=1) ** 2)))
                G_dir += 0.5 * float(np.sum(is_nn_b * np.sum(v * v, axis=1)))
        Q_dir /= 14.0
        G_dir /= 14.0

        # 7-mode Fourier sum (independent check)
        Q_fou = 0.0
        for l in range(7):
            a0 = sum(np.exp(-1j * math.pi * l * (2 * r) / 7.0) * u_arr[0, r] for r in range(7)) / 7.0
            a1 = sum(np.exp(-1j * math.pi * l * (2 * r + 5) / 7.0) * u_arr[1, r] for r in range(7)) / 7.0
            U = (a0 + a1) / 2.0
            o = (a1 - a0) / (2.0j)
            if l == 0:
                om = np.real((a1 - a0) / 2.0)
                v0 = SX + (2.0 * epsb)[:, None] * om
                Q_fou += 0.5 * float(np.sum(g_h * np.sum(v0 * v0, axis=1) + 4.0 * k_h * (np.sum(Xb * v0 * 1.0, axis=1) ** 2)))
            else:
                phi = math.pi * l * (ib + jb + 3 * kb) / 7.0
                c, s_ph = np.cos(phi), np.sin(phi)
                H00 = np.einsum("n,nij->ij", 1.0 - c, M_h)
                H01 = np.einsum("n,nij->ij", epsb * s_ph, M_h)
                H11 = np.einsum("n,nij->ij", 1.0 + (2.0 * epsb - 1.0) * c, M_h)
                Q_fou += float(np.real(
                    np.conj(U) @ H00 @ U + 2.0 * np.conj(U) @ H01 @ o + np.conj(o) @ H11 @ o
                ))
        return Q_dir, Q_fou, G_dir

    Q0_dir, Q0_fou, G0 = compute_Q_and_G(False)
    Q1_dir, Q1_fou, G1 = compute_Q_and_G(True)
    dG = G1 - G0
    dQ = Q1_dir - Q0_dir
    print(f"Original: Q_dir={Q0_dir:.14f}, |Q_fou - Q_dir|={abs(Q0_fou - Q0_dir):.3e} (author: 0.05439949295987)")
    print(f"Flipped:  Q_dir={Q1_dir:.14f}, |Q_fou - Q_dir|={abs(Q1_fou - Q1_dir):.3e} (author: 0.04554218704114)")
    print(f"Delta G = {dG:.12f} (exact 3/62500 = {3/62500:.12f})")
    print(f"Delta Q = {dQ:.14f} (author: -0.00885730591872)")
    print(f"Delta(Q - 5.46 G) = {dQ - 5.46 * dG:.14f} (author: -0.00911938591872)")
    assert abs(Q0_dir - 0.05439949295987) < 1e-11 and abs(Q0_fou - Q0_dir) < 1e-12
    assert abs(Q1_dir - 0.04554218704114) < 1e-11 and abs(Q1_fou - Q1_dir) < 1e-12
    assert abs(dG - 3.0 / 62500.0) < 1e-14
    assert abs(dQ - (-0.00885730591872)) < 1e-11
    assert abs((dQ - 5.46 * dG) - (-0.00911938591872)) < 1e-11


def main():
    t0 = time.perf_counter()
    a, h, e = check_reference_and_shapes()
    bonds, dist = enumerate_bonds(a, h)
    check_single_bond_and_controls(a, h, bonds, dist)
    data_map = check_origin_moments_and_controls(a, h, bonds, dist)
    check_wavevector_spot_grid(data_map)
    check_free_boundary_constants(a, h)
    check_example_json(a, h, bonds)
    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
