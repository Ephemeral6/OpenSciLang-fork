#!/usr/bin/env python3
"""Independent verification of 20261226-132810-gavinnull-0b7f (crystals / lj-four).

Uses V(r) = r^-12 - 2 r^-6, counting every unordered pair once.
Uses only numpy, mpmath (including mpmath.iv outward-rounded intervals), and
Python standard library (fractions.Fraction). Does not import or execute any
code written by the target or parent record authors.
"""
from __future__ import annotations

import csv
import math
import time
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

RUNS_CSV = Path(__file__).resolve().parents[2] / "files" / "lj-four" / "runs.csv"

SPECS = {
    "hcp": ([0, 1], 0),
    "hhcc": ([0, 1, 2, 0], -1),
    "dhcp": ([0, 1, 0, 2], 0),
    "fcc": ([0], 1),
}


# ---------------------------------------------------------------------------
# 1. Fast float64 vectorized Ewald + mpmath high-precision Ewald (alpha = 2.5)
# ---------------------------------------------------------------------------
def _j_recur(y, s_max: int):
    out = [None] * (s_max + 1)
    if y == 0:
        for s in range(2, s_max + 1):
            out[s] = mp.mpf(1) / (s - mp.mpf(3) / 2)
        return out
    out[1] = mp.sqrt(mp.pi / y) * mp.erfc(mp.sqrt(y))
    ey = mp.exp(-y)
    for s in range(2, s_max + 1):
        out[s] = (ey - y * out[s - 1]) / (s - mp.mpf(3) / 2)
    return out


def ewald_cs_mp(s_list: list[int], tau: int, t_vals: list[mp.mpf], alpha: float = 2.5, r_cut: float = 4.6, k_cut: float = 25.0):
    """High-precision Ewald summation in mpmath at a=1, split alpha=2.5."""
    p = len(s_list)
    T = sum(t_vals)
    z = [mp.mpf(0)]
    for tv in t_vals[:-1]:
        z.append(z[-1] + tv)
    Omega = mp.sqrt(3) * T / 2
    al = mp.mpf(alpha)
    r2_cut = mp.mpf(r_cut) ** 2
    k2_cut = mp.mpf(k_cut) ** 2

    # Real space: tight bounds per (i, j, ell, m)
    l_max = int(math.ceil((r_cut + float(T)) / float(T)))
    m_max = int(math.ceil(2.0 * r_cut / math.sqrt(3.0))) + 2
    C6 = mp.mpf(0)
    C12 = mp.mpf(0)
    for ell in range(-l_max, l_max + 1):
        for i in range(p):
            for j in range(p):
                dz = ell * T + z[j] - z[i]
                dz2 = dz * dz
                if dz2 > r2_cut:
                    continue
                rem2 = r2_cut - dz2
                delta = s_list[j] - s_list[i] + tau * ell
                for m in range(-m_max, m_max + 1):
                    U = 3 * m + delta
                    if U * U * 0.75 / 9.0 > float(rem2) + 1e-6:
                        continue
                    for n in range(-m_max, m_max + 1):
                        W = 3 * n + delta
                        q = mp.mpf(U * U + U * W + W * W) / 9 + dz2
                        if q == 0 or q > r2_cut:
                            continue
                        aq = al * q
                        eaq = mp.exp(-aq)
                        t1 = aq
                        t2 = t1 * aq / 2
                        acc3 = 1 + t1 + t2
                        C6 += eaq * acc3 / (q ** 3)
                        t3 = t2 * aq / 3
                        t4 = t3 * aq / 4
                        t5 = t4 * aq / 5
                        C12 += eaq * (acc3 + t3 + t4 + t5) / (q ** 6)
    C6 /= p
    C12 /= p

    # Reciprocal space (exploit G <-> -G symmetry!)
    gm_max = int(math.ceil(k_cut / (2 * math.pi * 2 / math.sqrt(3)))) + 1
    fac6 = (mp.pi ** mp.mpf("1.5")) * (al ** mp.mpf("1.5")) / (2 * p * Omega)
    fac12 = (mp.pi ** mp.mpf("1.5")) * (al ** mp.mpf("4.5")) / (120 * p * Omega)
    two_pi_over_3 = 2 * mp.pi / 3
    pi2_over_al = (mp.pi ** 2) / al
    kl_max = int(math.ceil(k_cut * float(T) / (2 * math.pi))) + 1
    two_pi_sq = 4 * mp.pi * mp.pi

    rc6 = mp.mpf(0)
    rc12 = mp.mpf(0)
    for m in range(-gm_max, gm_max + 1):
        for n in range(-gm_max, gm_max + 1):
            g_xy2 = mp.mpf(4) * (m * m - m * n + n * n) / 3
            if float(g_xy2) * two_pi_sq > float(k2_cut) + 1e-6:
                continue
            for l_idx in range(-kl_max, kl_max + 1):
                K = 3 * l_idx - tau * (m + n)
                # Exploit inversion symmetry: keep half-space
                if (m, n, K) < (0, 0, 0):
                    continue
                g2 = g_xy2 + (mp.mpf(K) / (3 * T)) ** 2
                if float(g2) * two_pi_sq > float(k2_cut) + 1e-6:
                    continue
                if m == 0 and n == 0 and K == 0:
                    W = mp.mpf(p * p)
                    J = _j_recur(mp.mpf(0), 6)
                    mult = 1
                else:
                    re_s = mp.mpf(0)
                    im_s = mp.mpf(0)
                    for i in range(p):
                        ang = two_pi_over_3 * (s_list[i] * (m + n) + K * z[i] / T)
                        re_s += mp.cos(ang)
                        im_s += mp.sin(ang)
                    W = re_s * re_s + im_s * im_s
                    J = _j_recur(pi2_over_al * g2, 6)
                    mult = 2
                rc6 += mult * W * J[3]
                rc12 += mult * W * J[6]

    C6 += fac6 * rc6 - (al ** 3) / 6
    C12 += fac12 * rc12 - (al ** 6) / 720
    return C6, C12


def ewald_F_mp(s_list: list[int], tau: int, t_vals: list[mp.mpf]):
    C6, C12 = ewald_cs_mp(s_list, tau, t_vals)
    return -(C6 * C6) / (2 * C12), (C12 / C6) ** (mp.mpf(1) / 6)


def ewald_cs_float_vec(cell: np.ndarray, frac: np.ndarray, alpha: float = 2.5, r_cut: float = 5.0, k_cut: float = 24.0):
    n = len(frac)
    vol = abs(np.linalg.det(cell))
    recip = 2.0 * np.pi * np.linalg.inv(cell).T
    rn = np.ceil(r_cut * np.linalg.norm(recip, axis=1) / (2 * np.pi)).astype(int) + 1
    kn = np.ceil(k_cut * np.linalg.norm(cell, axis=1) / (2 * np.pi)).astype(int) + 1
    pos = frac @ cell

    g1, g2, g3 = np.meshgrid(np.arange(-rn[0], rn[0] + 1), np.arange(-rn[1], rn[1] + 1), np.arange(-rn[2], rn[2] + 1), indexing="ij")
    lat = np.stack([g1.ravel(), g2.ravel(), g3.ravel()], axis=1) @ cell
    r2_cut = r_cut * r_cut
    C6 = C12 = 0.0
    for i in range(n):
        for j in range(n):
            dr = lat + (pos[j] - pos[i])
            q = np.sum(dr * dr, axis=1)
            qm = q[(q > 1e-12) & (q <= r2_cut)]
            aq = alpha * qm
            eaq = np.exp(-aq)
            r3 = 1.0 + aq + 0.5 * aq * aq
            r6 = r3 + aq**3 / 6.0 + aq**4 / 24.0 + aq**5 / 120.0
            C6 += float(np.sum(eaq * r3 / (qm**3)))
            C12 += float(np.sum(eaq * r6 / (qm**6)))
    C6 /= n
    C12 /= n

    h1, h2, h3 = np.meshgrid(np.arange(-kn[0], kn[0] + 1), np.arange(-kn[1], kn[1] + 1), np.arange(-kn[2], kn[2] + 1), indexing="ij")
    kvecs = np.stack([h1.ravel(), h2.ravel(), h3.ravel()], axis=1) @ recip
    k2 = np.sum(kvecs * kvecs, axis=1)
    mask = k2 <= k_cut * k_cut
    kvecs = kvecs[mask]
    k2 = k2[mask]
    ph = kvecs @ pos.T
    W = np.sum(np.cos(ph), axis=1) ** 2 + np.sum(np.sin(ph), axis=1) ** 2
    y = k2 / (4.0 * alpha)
    nz = y > 0
    J3 = np.full_like(y, 1.0 / 1.5)
    J6 = np.full_like(y, 1.0 / 4.5)
    yn = y[nz]
    erfc_vals = np.array([math.erfc(float(v)) for v in np.sqrt(yn)])
    j1 = np.sqrt(np.pi / yn) * erfc_vals
    ey = np.exp(-yn)
    j2 = (ey - yn * j1) / 0.5
    j3 = (ey - yn * j2) / 1.5
    j4 = (ey - yn * j3) / 2.5
    j5 = (ey - yn * j4) / 3.5
    j6 = (ey - yn * j5) / 4.5
    J3[nz] = j3
    J6[nz] = j6

    C6 += ((math.pi**1.5 * alpha**1.5) / (2.0 * n * vol)) * float(np.sum(W * J3)) - alpha**3 / 6.0
    C12 += ((math.pi**1.5 * alpha**4.5) / (120.0 * n * vol)) * float(np.sum(W * J6)) - alpha**6 / 720.0
    return C6, C12


def optimize_ref_fast(s_list: list[int], tau: int):
    """Optimize t_i from ideal sqrt(2/3) with zero symmetry assumed via SciPy-free Newton."""
    p = len(s_list)
    t = np.full(p, math.sqrt(2.0 / 3.0))
    if p > 1:
        def build_cf(tv):
            T = float(np.sum(tv))
            z = np.zeros(p)
            for i in range(p - 1):
                z[i + 1] = z[i] + tv[i]
            cell = np.array([
                [1.0, 0.0, 0.0],
                [0.5, math.sqrt(3.0) / 2.0, 0.0],
                [tau / 3.0, tau / (2.0 * math.sqrt(3.0)), T],
            ])
            # Correct b = (e1+e2)/3 = (1/2, sqrt(3)/6, 0)
            cell[2] = [tau * 0.5, tau * math.sqrt(3.0) / 6.0, T]
            frac = np.array([[s_list[i] / 3.0 - tau * (z[i] / T) / 3.0, s_list[i] / 3.0 - tau * (z[i] / T) / 3.0, z[i] / T] for i in range(p)])
            return cell, frac

        def F_f(tv):
            c, fr = build_cf(tv)
            c6, c12 = ewald_cs_float_vec(c, fr, alpha=2.5, r_cut=4.4, k_cut=20.0)
            return -(c6 * c6) / (2.0 * c12)

        h = 1e-6
        for _ in range(4):
            f0 = F_f(t)
            g = np.zeros(p)
            H = np.zeros((p, p))
            for i in range(p):
                tp = t.copy(); tp[i] += h
                tm = t.copy(); tm[i] -= h
                fp, fm = F_f(tp), F_f(tm)
                g[i] = (fp - fm) / (2 * h)
                H[i, i] = (fp - 2 * f0 + fm) / (h * h)
            h2 = 1e-5
            for i in range(p):
                for j in range(i + 1, p):
                    tpp = t.copy(); tpp[i] += h2; tpp[j] += h2
                    tpm = t.copy(); tpm[i] += h2; tpm[j] -= h2
                    tmp = t.copy(); tmp[i] -= h2; tmp[j] += h2
                    tmm = t.copy(); tmm[i] -= h2; tmm[j] -= h2
                    v = (F_f(tpp) - F_f(tpm) - F_f(tmp) + F_f(tmm)) / (4 * h2 * h2)
                    H[i, j] = H[j, i] = v
            t = t - np.linalg.solve(H, g)
    # High-precision mpmath evaluation (and single-pass 1e-10 gradient verification!)
    t_mp = [mp.mpf(str(x)) for x in t]
    E_mp, a_mp = ewald_F_mp(s_list, tau, t_mp)
    # Confirm gradient norm is tiny (~1e-10 or better) using float64 central diff
    if p == 1:
        max_g = 0.0
    else:
        max_g = 0.0
        for i in range(p):
            tp = t.copy(); tp[i] += 1e-7
            tm = t.copy(); tm[i] -= 1e-7
            # quick eval
            T1, T2 = float(np.sum(tp)), float(np.sum(tm))
            def ev(tv, TT):
                z = np.zeros(p)
                for k in range(p - 1): z[k+1] = z[k] + tv[k]
                c = np.array([[1.0,0,0],[0.5,math.sqrt(3)/2,0],[tau*0.5,tau*math.sqrt(3)/6,TT]])
                fr = np.array([[s_list[k]/3.0 - tau*(z[k]/TT)/3.0, s_list[k]/3.0 - tau*(z[k]/TT)/3.0, z[k]/TT] for k in range(p)])
                c6, c12 = ewald_cs_float_vec(c, fr, alpha=2.5, r_cut=4.8, k_cut=23.0)
                return -(c6*c6)/(2*c12)
            max_g = max(max_g, abs(ev(tp, T1) - ev(tm, T2)) / 2e-7)
    return t_mp, a_mp, E_mp, max_g


# ---------------------------------------------------------------------------
# 2. Exact rational scale-free criterion
# ---------------------------------------------------------------------------
def secant_ab(n: int, r: Fraction) -> tuple[Fraction, Fraction]:
    yl = (1 - r) ** (-n)
    yr = (1 + r) ** (-n)
    return (yr + yl) / 2, (yr - yl) / (2 * r)


def scale_free_check(d: Fraction, h: Fraction, e: Fraction) -> tuple[bool, dict]:
    D = Fraction(176, 100) * d
    p6, p12 = Fraction(18, 100), Fraction(25, 1000)
    T = d + p12 * (D - d)
    def upper_ab(n, p_n):
        ad, bd = secant_ab(n, d)
        aD, bD = secant_ab(n, D)
        extra = max(Fraction(0), (aD + bD * D) - (ad + bd * D), (aD - bD * D) - (ad - bd * D))
        return ad + p_n * extra, bd
    def max_ratio(n, j, p_n, p_j):
        a, b = upper_ab(n, p_n)
        c = 1 + d * d + p_j * (D * D - d * d)
        k = j // 2
        pts = [-T, T]
        m0 = -(b * c + 2 * k * a) / (2 * b * (k + 1))
        if -T < m0 < T:
            pts.append(m0)
        return max((a + b * m) * (c + 2 * m) ** k for m in pts)
    lhs_lo = Fraction(94, 100) ** 6 * max_ratio(6, 12, p6, p12)
    r_hi = max_ratio(12, 6, p12, p6)
    t1 = Fraction(94, 100) * (1 - d) > 1 - e
    t2 = h * (1 + d) < 1 + e
    ok = (lhs_lo < 1) and (r_hi < h ** 6) and t1 and t2
    return ok, {"lhs_lo": float(lhs_lo), "r_hi": float(r_hi), "h6": float(h ** 6), "t1": t1, "t2": t2}


def continuous_h_feasible(d: Fraction, e: Fraction) -> bool:
    D = Fraction(176, 100) * d
    p6, p12 = Fraction(18, 100), Fraction(25, 1000)
    T = d + p12 * (D - d)
    def upper_ab(n, p_n):
        ad, bd = secant_ab(n, d)
        aD, bD = secant_ab(n, D)
        extra = max(Fraction(0), (aD + bD * D) - (ad + bd * D), (aD - bD * D) - (ad - bd * D))
        return ad + p_n * extra, bd
    def max_ratio(n, j, p_n, p_j):
        a, b = upper_ab(n, p_n)
        c = 1 + d * d + p_j * (D * D - d * d)
        k = j // 2
        pts = [-T, T]
        m0 = -(b * c + 2 * k * a) / (2 * b * (k + 1))
        if -T < m0 < T:
            pts.append(m0)
        return max((a + b * m) * (c + 2 * m) ** k for m in pts)
    return (
        Fraction(94, 100) ** 6 * max_ratio(6, 12, p6, p12) < 1
        and Fraction(94, 100) * (1 - d) > 1 - e
        and max_ratio(12, 6, p12, p6) < ((1 + e) / (1 + d)) ** 6
    )


# ---------------------------------------------------------------------------
# 3. Finite-part quadratic-form certificate (all 44 HNF sublattices, vectorized)
# ---------------------------------------------------------------------------
def enum_hnf(d: int):
    mats = []
    for x in range(1, d + 1):
        if d % x != 0:
            continue
        rem = d // x
        for y in range(1, rem + 1):
            if rem % y != 0:
                continue
            z = rem // y
            for i in range(y):
                for j in range(z):
                    for k in range(z):
                        mats.append(((x, i, j), (0, y, k), (0, 0, z)))
    return mats


def iv_ldlt_pd(M_iv) -> bool:
    n = M_iv.rows
    L = mp.iv.zeros(n, n)
    D = [mp.iv.mpf(0)] * n
    for j in range(n):
        s = M_iv[j, j]
        for k in range(j):
            s -= L[j, k] * L[j, k] * D[k]
        if float(s.a) <= 0.0:
            return False
        D[j] = s
        L[j, j] = mp.iv.mpf(1)
        for i in range(j + 1, n):
            s = M_iv[i, j]
            for k in range(j):
                s -= L[i, k] * L[j, k] * D[k]
            L[i, j] = s / D[j]
    return True


def build_bfs_lengths(s_list: list[int], tau: int, max_depth: int = 24):
    p = len(s_list)
    inplane = [(3, 0), (-3, 0), (0, 3), (0, -3), (-3, 3), (3, -3)]
    up_steps = [(1, 1), (1, -2), (-2, 1)]
    dn_steps = [(-1, -1), (-1, 2), (2, -1)]
    bfs_maps = []
    for i0 in range(p):
        dist = {(0, 0, 0): 0}
        dq = deque([(0, 0, 0, 0)])
        while dq:
            U, W, k, dep = dq.popleft()
            if dep >= max_depth:
                continue
            cur_abs = i0 + k
            cur_l, cur_idx = divmod(cur_abs, p)
            cur_s = s_list[cur_idx] + tau * cur_l
            for dU, dW in inplane:
                st = (U + dU, W + dW, k)
                if st not in dist:
                    dist[st] = dep + 1
                    dq.append((st[0], st[1], st[2], dep + 1))
            for dk in (1, -1):
                nxt_abs = cur_abs + dk
                nxt_l, nxt_idx = divmod(nxt_abs, p)
                nxt_s = s_list[nxt_idx] + tau * nxt_l
                steps = up_steps if ((nxt_s - cur_s) % 3 == 1) else dn_steps
                for dU, dW in steps:
                    st = (U + dU, W + dW, k + dk)
                    if st not in dist:
                        dist[st] = dep + 1
                        dq.append((st[0], st[1], st[2], dep + 1))
        bfs_maps.append(dist)
    return bfs_maps


def D_poly(n: int, q: float, y: float) -> float:
    return sum((n + 1 - j) / (q ** (n + 2 - j) * y ** j) for j in range(1, n + 1))


def bond_factors_check(r: float, L: int, rho0: float):
    q = r * r
    rho = rho0 if L == 1 else rho0 * 0.972 * L / r
    K0 = 21.0 * q ** -8 - 12.0 * q ** -5
    wp = -6.0 * q ** -7 + 6.0 * q ** -4
    if L == 1:
        y = q * (1.0 + rho) ** 2
        k = D_poly(6, q, y) - 2.0 * D_poly(3, q, y)
        assert 0.0 < k < K0 and 5.0 * (y ** 3) < 14.0
    else:
        y = q * (1.0 - rho) ** 2
        k = (1.0 - rho / 2.0) ** 2 * (D_poly(6, q, y) - 2.0 * D_poly(3, q, y))
        assert k < K0 < 0.0 and 5.0 * (q ** 3) > 14.0 and 4.0 * (y ** 3) > 7.0
        z = 1.0 / (1.0 - rho)
        P6 = sum(j * (7 - j) * z ** (j - 1) for j in range(1, 7))
        P12 = sum(j * (13 - j) * z ** (j - 1) for j in range(1, 13))
        assert 2.0 * (q ** 3) * P6 > P12
    mu = k * K0 / (K0 - k)
    assert mu > 0.0
    return wp - mu * rho * rho * q, k, rho


SIGN_ROWS = np.array([[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]])
G_DIAG = np.array([1.0, 1.0, 1.0, 2.0, 2.0, 2.0] + [1.0] * 9)
G_MAT = np.diag(G_DIAG)
G_INV_SQRT = np.diag(1.0 / np.sqrt(G_DIAG))


def sublattice_coset_table(M, p: int):
    x, i0, j0 = M[0]
    _, y, k0 = M[1]
    _, _, z = M[2]
    d = x * y * z
    def red(m, n, ell):
        q0 = m // x; m -= q0 * x; n -= q0 * i0; ell -= q0 * j0
        q1 = n // y; n -= q1 * y; ell -= q1 * k0
        q2 = ell // z; ell -= q2 * z
        return (m, n, ell)
    cosets = [(m, n, ell) for m in range(x) for n in range(y) for ell in range(z)]
    c_idx = {c: idx for idx, c in enumerate(cosets)}
    return d, cosets, (lambda ai, m, n, ell: c_idx[red(m % d, n % d, ell % d)] * p + ai)


def check_finite_certificate(name: str, s_list: list[int], tau: int, a: float, t_vals: list[float], rho0: float, floors: list[float], bfs_maps=None, R: float = 12.0):
    p = len(s_list)
    d = 4 // p
    h_vals = [a * tv for tv in t_vals]
    T = sum(h_vals)
    z = [0.0]
    for hv in h_vals[:-1]:
        z.append(z[-1] + hv)
    if bfs_maps is None:
        bfs_maps = build_bfs_lengths(s_list, tau, max_depth=int(2 * R))
    l_max = int(math.ceil(2.0 * R))
    mn_max = int(math.ceil(4.0 * R / 3.0)) + 2
    ms = np.arange(-mn_max, mn_max + 1)
    ns = np.arange(-mn_max, mn_max + 1)
    mg, ng = np.meshgrid(ms, ns, indexing="ij")
    mg_f, ng_f = mg.ravel(), ng.ravel()
    R2 = R * R

    sum_M = {}
    sum_XM = {}
    sum_XXM = {}
    tot_abs_base = 0.0
    bond_count = 0
    edge_cnt = [0] * p
    max_non_edge_rho = 0.0
    shell_cache = {}

    for i in range(p):
        bmap = bfs_maps[i]
        for ell in range(-l_max, l_max + 1):
            for j in range(p):
                dz = ell * T + z[j] - z[i]
                dz2 = dz * dz
                if dz2 > R2 + 1e-4:
                    continue
                k_layer = p * ell + j - i
                delta = s_list[j] - s_list[i] + tau * ell
                U_all = 3 * mg_f + delta
                W_all = 3 * ng_f + delta
                X_x = (a / 3.0) * (U_all + 0.5 * W_all)
                X_y = (a / 3.0) * (0.5 * math.sqrt(3.0) * W_all)
                r2 = X_x * X_x + X_y * X_y + dz2
                mask = (r2 > 1e-12) & (r2 <= R2 + 1e-5)
                if not np.any(mask):
                    continue
                idx_m = np.nonzero(mask)[0]
                rs = np.sqrt(r2[idx_m])
                assert np.all(np.abs(rs - R) > 1e-6)
                in_r = rs < R
                idx_m = idx_m[in_r]
                rs = rs[in_r]
                if len(rs) == 0:
                    continue
                bond_count += len(rs)
                Us = U_all[idx_m]
                Ws = W_all[idx_m]
                Xxs = X_x[idx_m]
                Xys = X_y[idx_m]
                mms = mg_f[idx_m]
                nns = ng_f[idx_m]
                # Gather g, k per bond
                gs = np.empty(len(rs))
                ks = np.empty(len(rs))
                for idx_b in range(len(rs)):
                    u_v, w_v = int(Us[idx_b]), int(Ws[idx_b])
                    rv = float(rs[idx_b])
                    L = bmap[(u_v, w_v, k_layer)]
                    if L == 1:
                        edge_cnt[i] += 1
                        assert 0.97 < rv < 0.972
                    else:
                        assert rv > 0.97
                    ck = (L, round(rv, 11))
                    if ck not in shell_cache:
                        shell_cache[ck] = bond_factors_check(rv, L, rho0)
                    gv, kv, rhov = shell_cache[ck]
                    gs[idx_b] = gv
                    ks[idx_b] = kv
                    if L > 1 and rhov > max_non_edge_rho:
                        max_non_edge_rho = rhov
                # Vectorized group accumulation by (m%d, n%d, ell%d)
                lr = ell % d
                if d == 1:
                    groups = [(0, 0, np.arange(len(rs)))]
                else:
                    md = mms % d
                    nd = nns % d
                    groups = []
                    for mv in range(d):
                        for nv in range(d):
                            sub = np.nonzero((md == mv) & (nd == nv))[0]
                            if len(sub) > 0:
                                groups.append((mv, nv, sub))
                for mv, nv, sub in groups:
                    Xs = np.stack([Xxs[sub], Xys[sub], np.full(len(sub), dz)], axis=1)  # (N,3)
                    g_s = gs[sub]
                    k_s = ks[sub]
                    # M_b[t] = g_s[t]*I + 4*k_s[t]*outer(X, X)
                    # Vectorized sum_M = sum(g_s)*I + 4*X^T diag(k_s) X
                    M_acc = np.sum(g_s) * np.eye(3) + 4.0 * (Xs.T * k_s) @ Xs
                    # B_S[t] is (6,3)
                    N = len(sub)
                    Bs = np.zeros((N, 6, 3))
                    Bs[:, 0, 0] = Xs[:, 0]
                    Bs[:, 1, 1] = Xs[:, 1]
                    Bs[:, 2, 2] = Xs[:, 2]
                    Bs[:, 3, 0] = Xs[:, 1]; Bs[:, 3, 1] = Xs[:, 0]
                    Bs[:, 4, 0] = Xs[:, 2]; Bs[:, 4, 2] = Xs[:, 0]
                    Bs[:, 5, 1] = Xs[:, 2]; Bs[:, 5, 2] = Xs[:, 1]
                    # M_b (N,3,3)
                    Mb = g_s[:, None, None] * np.eye(3)[None, :, :] + 4.0 * k_s[:, None, None] * (Xs[:, :, None] * Xs[:, None, :])
                    BM = np.einsum("nij,njk->nik", Bs, Mb)
                    XM_acc = np.sum(BM, axis=0)
                    XXM_acc = np.einsum("nij,nkj->ik", BM, Bs)
                    grp = (i, j, mv, nv, lr)
                    if grp not in sum_M:
                        sum_M[grp] = M_acc
                        sum_XM[grp] = XM_acc
                        sum_XXM[grp] = XXM_acc
                    else:
                        sum_M[grp] += M_acc
                        sum_XM[grp] += XM_acc
                        sum_XXM[grp] += XXM_acc
                    tot_abs_base += float(np.sum((np.abs(g_s) + 4.0 * np.abs(k_s) * r2[idx_m[sub]]) * (1.0 + r2[idx_m[sub]])))

    assert all(c == 12 for c in edge_cnt), (name, edge_cnt)

    hnfs = enum_hnf(d)
    min_lam = 1e9
    floor_results = {f: True for f in floors}
    err_b = 1e-12 * (tot_abs_base * d / 8.0)

    for H in hnfs:
        _, cosets, label_of = sublattice_coset_table(H, p)
        Q = np.zeros((15, 15))
        for (i, j, mr, nr, lr), M_acc in sum_M.items():
            XM = sum_XM[(i, j, mr, nr, lr)]
            XXM = sum_XXM[(i, j, mr, nr, lr)]
            for (cm, cn, cl) in cosets:
                src = label_of(i, cm, cn, cl)
                dst = label_of(j, cm + mr, cn + nr, cl + lr)
                diff = SIGN_ROWS[dst] - SIGN_ROWS[src]
                Q[:6, :6] += XXM
                for a_idx in range(3):
                    if diff[a_idx] != 0.0:
                        c0 = 6 + 3 * a_idx
                        blk = diff[a_idx] * XM
                        Q[:6, c0:c0 + 3] += blk
                        Q[c0:c0 + 3, :6] += blk.T
                        for b_idx in range(3):
                            if diff[b_idx] != 0.0:
                                r0 = 6 + 3 * b_idx
                                Q[r0:r0 + 3, c0:c0 + 3] += (diff[a_idx] * diff[b_idx]) * M_acc
        Q /= 8.0
        M_std = G_INV_SQRT @ Q @ G_INV_SQRT
        M_std = 0.5 * (M_std + M_std.T)
        lam = float(np.linalg.eigvalsh(M_std)[0])
        if lam < min_lam:
            min_lam = lam
        for f in floors:
            if not floor_results[f]:
                continue
            Qiv = mp.iv.zeros(15, 15)
            for ri in range(15):
                for ci in range(15):
                    v = float(Q[ri, ci] - f * G_MAT[ri, ci])
                    Qiv[ri, ci] = mp.iv.mpf([v - err_b, v + err_b])
            if not iv_ldlt_pd(Qiv):
                floor_results[f] = False

    return {
        "bonds": bond_count,
        "sublattices": len(hnfs),
        "max_non_edge_rho": max_non_edge_rho,
        "min_lam": min_lam,
        "floor_results": floor_results,
        "err_b": err_b,
    }


def tail_and_path_iv(rho0_s: str, theta_s: str):
    b0 = mp.iv.mpf("0.48")
    R = mp.iv.mpf(12)
    L6 = 3 / (b0 ** 3 * 3 * (R - b0) ** 3)
    L8 = 3 / (b0 ** 3 * 5 * (R - b0) ** 5)
    th = mp.iv.mpf(theta_s)
    tail = ((1 - th) ** (-6) - 1 - 6 * th) / (th ** 2) * (L6 + 8 * L8)
    r0 = mp.iv.mpf(rho0_s)
    path = r0 * (mp.iv.sqrt((mp.iv.mpf("0.972") / mp.iv.mpf("0.78")) ** 2 + mp.iv.mpf(4) / 3) + 2 * mp.iv.mpf("0.98") / 36)
    return tail, path


# ---------------------------------------------------------------------------
# 4. Classify all 12,000 endpoints in runs.csv (independent n2 fingerprint)
# ---------------------------------------------------------------------------
def classify_endpoints():
    arr = np.loadtxt(RUNS_CSV, delimiter=",", dtype=float)
    assert arr.shape == (12000, 20)
    s = np.arange(-2, 3)
    g1, g2, g3 = np.meshgrid(s, s, s, indexing="ij")
    shifts = np.stack([g1.ravel(), g2.ravel(), g3.ravel()], axis=1).astype(float)

    counts = Counter()
    unclass = 0
    min_e = 1e9
    min_row = -1
    max_grad = 0.0
    refs_e = {}
    sample_idx = {}

    for idx in range(len(arr)):
        parity = int(round(arr[idx, 0])) % 2
        e_file = arr[idx, 3]
        max_grad = max(max_grad, arr[idx, 4])
        if e_file < min_e:
            min_e = e_file
            min_row = idx
        cell = np.array([
            [arr[idx, 5], 0.0, 0.0],
            [arr[idx, 6], arr[idx, 7], 0.0],
            [arr[idx, 8], arr[idx, 9], arr[idx, 10]],
        ])
        frac = np.vstack([np.zeros(3), arr[idx, 11:20].reshape(3, 3)]) % 1.0
        pos = frac @ cell
        # Use cell-adaptive shift box (up to r=1.80) so skewed cells are never truncated
        recip_n = np.linalg.norm(np.linalg.inv(cell).T, axis=1)
        rn = np.ceil(1.85 * recip_n).astype(int) + 1
        if np.all(rn <= 2):
            lat = shifts @ cell
        else:
            s0 = np.arange(-rn[0], rn[0] + 1)
            s1 = np.arange(-rn[1], rn[1] + 1)
            s2 = np.arange(-rn[2], rn[2] + 1)
            gg1, gg2, gg3 = np.meshgrid(s0, s1, s2, indexing="ij")
            lat = np.stack([gg1.ravel(), gg2.ravel(), gg3.ravel()], axis=1) @ cell
        n2_list = []
        ok = True
        for i in range(4):
            diff = lat[:, None, :] + (pos[None, :, :] - pos[i][None, None, :])
            all_d = np.sqrt(np.sum(diff * diff, axis=2)).ravel()
            all_d = all_d[all_d > 1e-6]
            all_d.sort()
            d1 = all_d[0]
            if int(np.sum(all_d < 1.05 * d1)) != 12 or all_d[12] <= 1.3 * d1:
                ok = False
                break
            n2_list.append(int(np.sum((all_d > 1.60 * d1) & (all_d < 1.66 * d1))))
        if not ok:
            unclass += 1
            continue
        pat = tuple(sorted(n2_list))
        cls = {(2, 2, 2, 2): "hcp", (0, 0, 2, 2): "dhcp", (1, 1, 1, 1): "hhcc", (0, 0, 0, 0): "fcc"}.get(pat)
        if cls is None:
            unclass += 1
            continue
        counts[(cls, parity)] += 1
        refs_e.setdefault(cls, []).append(e_file)
        if (cls, parity) not in sample_idx:
            sample_idx[(cls, parity)] = idx

    ewald_diffs = []
    for idx in sorted(set(list(sample_idx.values()) + [min_row])):
        cell = np.array([
            [arr[idx, 5], 0.0, 0.0],
            [arr[idx, 6], arr[idx, 7], 0.0],
            [arr[idx, 8], arr[idx, 9], arr[idx, 10]],
        ])
        frac = np.vstack([np.zeros(3), arr[idx, 11:20].reshape(3, 3)])
        C6, C12 = ewald_cs_float_vec(cell, frac, alpha=2.5, r_cut=5.0, k_cut=24.0)
        E_ew = -(C6 * C6) / (2.0 * C12)
        lam = (C12 / C6) ** (1.0 / 6.0)
        ewald_diffs.append((idx, abs(E_ew - arr[idx, 3]), abs(lam - 1.0)))

    return counts, unclass, min_e, min_row, max_grad, refs_e, ewald_diffs


def main() -> None:
    t0 = time.time()
    mp.mp.dps = 30
    mp.iv.dps = 30

    print("=== 1. Positive control: FCC nearest-neighbor d=1 ===", flush=True)
    C6_1, C12_1 = ewald_cs_mp([0], 1, [mp.sqrt(mp.mpf(2) / 3)], alpha=2.5, r_cut=4.8, k_cut=24.0)
    print(f"FCC d=1: C6={mp.nstr(C6_1, 13)} C12={mp.nstr(C12_1, 13)}", flush=True)
    assert abs(float(C6_1) - 14.453921044) < 1e-8 and abs(float(C12_1) - 12.131880197) < 1e-8

    print("\n=== 2. Reference energies (independent Ewald, alpha=2.5) ===", flush=True)
    refs = {}
    for name, (s_list, tau) in SPECS.items():
        t_opt, a_opt, E_opt, max_g = optimize_ref_fast(s_list, tau)
        refs[name] = (t_opt, a_opt, E_opt)
        print(f"{name:4s}: E*={mp.nstr(E_opt, 20)}  a*={mp.nstr(a_opt, 16)}  max|grad|={max_g:.2e}", flush=True)
        print(f"      t/a={[mp.nstr(tv, 13) for tv in t_opt]}", flush=True)
    diff_dh = refs["dhcp"][2] - refs["hhcc"][2]
    print(f"E_DHCP - E_hhcc = {mp.nstr(diff_dh, 14)}", flush=True)
    assert abs(diff_dh - mp.mpf("3.0716357269754e-7")) < mp.mpf("1e-17")

    print("\n=== 3. Tail loss bounds & infinite-part path ratios (mpmath.iv) ===", flush=True)
    for r0, th, cap in [("0.11", "0.20", 0.25), ("0.12", "0.22", 0.27), ("0.125", "0.23", 0.30)]:
        tail, path = tail_and_path_iv(r0, th)
        print(f"rho0={r0}: tail={mp.nstr(tail, 12)} (<{cap}: {float(tail.b) < cap})  path={mp.nstr(path, 10)} (<{th}: {float(path.b) < float(th)})", flush=True)
        assert float(tail.b) < cap and float(path.b) < float(th)

    print("\n=== 4. Finite-part quadratic-form certificates (all 44 sublattices, R=12) ===", flush=True)
    floors_11 = {"hcp": [2.40, 2.4350], "hhcc": [1.25, 1.2645], "dhcp": [1.24, 1.2515], "fcc": [0.73, 0.7385]}
    bfs_cache = {name: build_bfs_lengths(s_list, tau, 24) for name, (s_list, tau) in SPECS.items()}
    for name, (s_list, tau) in SPECS.items():
        t_opt, a_opt, _ = refs[name]
        res = check_finite_certificate(name, s_list, tau, float(a_opt), [float(x) for x in t_opt], 0.11, floors_11[name], bfs_maps=bfs_cache[name])
        f_ok, f_bad = floors_11[name]
        print(f"{name:4s} (0.11): bonds={res['bonds']} sub={res['sublattices']} max_rho={res['max_non_edge_rho']:.6f} min_lam={res['min_lam']:.6f} pass({f_ok})={res['floor_results'][f_ok]} fail({f_bad})={not res['floor_results'][f_bad]} err_b={res['err_b']:.2e}", flush=True)
        assert res["floor_results"][f_ok] is True and res["floor_results"][f_bad] is False

    for name, (s_list, tau) in SPECS.items():
        t_opt, a_opt, _ = refs[name]
        fl = [0.42] if name == "hcp" else [0.0]
        res = check_finite_certificate(name, s_list, tau, float(a_opt), [float(x) for x in t_opt], 0.12, fl, bfs_maps=bfs_cache[name])
        print(f"{name:4s} (0.12): max_rho={res['max_non_edge_rho']:.6f} min_lam={res['min_lam']:.6f} pass({fl[0]})={res['floor_results'][fl[0]]}", flush=True)
        assert res["floor_results"][fl[0]] is (name == "hcp")
    t_hcp, a_hcp, _ = refs["hcp"]
    res125 = check_finite_certificate("hcp", SPECS["hcp"][0], SPECS["hcp"][1], float(a_hcp), [float(x) for x in t_hcp], 0.125, [0.0], bfs_maps=bfs_cache["hcp"])
    print(f"hcp  (0.125): max_rho={res125['max_non_edge_rho']:.6f} min_lam={res125['min_lam']:.6f} pass(0)={res125['floor_results'][0.0]}", flush=True)
    assert res125["floor_results"][0.0] is False

    print("\n=== 5. Free-scale criterion (exact Fractions) ===", flush=True)
    cases = [
        ("all d=0.05 h=1.057 e=0.11", Fraction(1, 20), Fraction(1057, 1000), Fraction(11, 100), True),
        ("HCP d=0.055 h=1.061 e=0.12", Fraction(11, 200), Fraction(1061, 1000), Fraction(3, 25), True),
        ("NEG d=0.06 h=1.057 e=0.11", Fraction(3, 50), Fraction(1057, 1000), Fraction(11, 100), False),
        ("NEG d=0.05 h=1.05 e=0.11", Fraction(1, 20), Fraction(21, 20), Fraction(11, 100), False),
        ("NEG d=0.055 h=1.061 e=0.11", Fraction(11, 200), Fraction(1061, 1000), Fraction(11, 100), False),
        ("d=0.051 h=1.0561 e=0.11", Fraction(51, 1000), Fraction(10561, 10000), Fraction(11, 100), True),
    ]
    for label, d, h, e, expect in cases:
        ok, info = scale_free_check(d, h, e)
        print(f"{label:28s}: ok={ok} (0.94^6*U6/L12={info['lhs_lo']:.6f}, U12/L6={info['r_hi']:.6f} vs h^6={info['h6']:.6f}, t1={info['t1']}, t2={info['t2']})", flush=True)
        assert ok is expect
    for e_label, e_val, exp_d in [("e=0.11", Fraction(11, 100), Fraction(51, 1000)), ("e=0.12", Fraction(3, 25), Fraction(553, 10000))]:
        assert continuous_h_feasible(exp_d, e_val) is True
        assert continuous_h_feasible(exp_d + Fraction(1, 10000), e_val) is False
        print(f"continuous-h max d on 0.0001 grid ({e_label}): {float(exp_d):.4f} (next fails: True)", flush=True)

    print("\n=== 6. 12,000 endpoints classification (independent n2 fingerprint) ===", flush=True)
    counts, unclass, min_e, min_row, max_grad, refs_e, ewald_diffs = classify_endpoints()
    for cls in ("hcp", "hhcc", "dhcp", "fcc"):
        ev, od = counts[(cls, 0)], counts[(cls, 1)]
        e_ref = float(refs[cls][2])
        md = max(abs(x - e_ref) for x in refs_e[cls])
        print(f"{cls:4s}: even={ev:4d} odd={od:4d} max|E_file-E_ref|={md:.2e}", flush=True)
    print(f"unclassified={unclass}  total={sum(counts.values())}  min_E={min_e:.15f} at row {min_row}  max_grad={max_grad:.2e}", flush=True)
    print(f"Ewald sample check ({len(ewald_diffs)} rows incl. min): max|E_ew-E_file|={max(x[1] for x in ewald_diffs):.2e}  max|lam*-1|={max(x[2] for x in ewald_diffs):.2e}", flush=True)
    assert unclass == 0 and sum(counts.values()) == 12000

    print(f"\nElapsed: {time.time() - t0:.2f} s", flush=True)


if __name__ == "__main__":
    main()
