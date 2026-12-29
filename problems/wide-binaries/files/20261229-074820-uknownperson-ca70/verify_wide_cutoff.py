"""Independent verification of OpenSciLang record `wide-cutoff`.

Pure analytical/quadrature verification from the formulas in `proof.md` and comparison
against the CC BY 4.0 attachment `bounds.csv` (96 rows). Does NOT read or execute any
author Python code.

Verifies:
1. Section 1 (Full thermal f(e)=2e):
   - Smooth trigonometric quadrature for K(t), cross-checked against exact Beta N0(0).
   - All 8 rows of Table 1 (untruncated fraction, peak x*, max relative rise, return x).
   - Strict log-concavity check (d^2/dg^2 log f_d(g) < 0) on (0, 2-d).
   - gamma=-1, u>1 at x=0.5 (4.5519%); a_max/a_min (40.78, 313.19);
     gamma=-0.5 untruncated median (~0.561780) and peak median in [0.5710744, 0.5710745].
2. Section 2 (Truncated thermal e <= 0.999):
   - All 8 geometric upper bounds (gamma=-0.5,-1,-1.5,-2; u>1 and u>1.2) by integrating
     the positive part of the Section 6 log-derivative upper bound using radial L(g)
     and angle P(g) bounds (with adaptive interval refinement).
   - Far-end x >= 0.5 upper bounds (< 80% for u>1, < 8% for u>1.2).
   - Direct angular quadrature for gamma=-0.5: x=0.05 (u>1 -> +0.30435%) and
     x=0.0075 (u>1.2 -> +0.02303%).
3. Section 3 (Other eccentricity distributions, bounds.csv all 96 rows):
   - Independent computation of eps(x) and L (radial) for circle and alpha=0,1,1.32
     (e0=0.999) via exact R-CDF / J_alpha(f) quadrature, checked against all 96 rows.
   - Headline x <= 0.01 -> eps < 0.001169; circular exact 1/3 - sqrt(3)/(2*pi) and 46.31%;
     full thermal gamma=-1, x=0.1 eps=0.008618 vs u>1 drop ~0.000267.
4. Section 4 (Tapering outer edge & step counterexample):
   - Step counterexample (0.0001371731 vs 0.06644136, ratio in (484, 485)).
   - Numerical check of concave tapering h(a) = exp(-a/a0) staying below 1.002938.
"""

import csv
import io
import math
import os
import sys
import time

import numpy as np
from scipy import integrate, optimize, special

GX64, GW64 = np.polynomial.legendre.leggauss(64)
TH_N = 0.5 * (math.pi / 2.0) * (GX64 + 1.0)
TH_W = 0.5 * (math.pi / 2.0) * GW64
SIN_TH = np.sin(TH_N)
COS_TH = np.cos(TH_N)
SIN2_TH = SIN_TH * SIN_TH
COS2_TH = COS_TH * COS_TH

GX96, GW96 = np.polynomial.legendre.leggauss(96)
S96 = 0.5 * (GX96 + 1.0)
W96 = 0.5 * GW96

E0 = 0.999
B_TRUNC = 1.0 - E0 * E0


def K_vec(t):
    """Smooth exact 64-pt Gauss-Legendre evaluation of K(t) for scalar or 1D array t.
    Substitution: S = 1 - (1 - a)*sin^2(theta), a = t/2.
    """
    arr = np.atleast_1d(np.asarray(t, dtype=np.float64))
    out = np.zeros_like(arr)
    mask = (arr > 0.0) & (arr < 2.0)
    if np.any(mask):
        tv = arr[mask]
        a = 0.5 * tv
        oma = (1.0 - a)[:, None]
        S = 1.0 - oma * SIN2_TH[None, :]
        denom = (S * S) * np.sqrt(2.0 - oma * SIN2_TH[None, :])
        integrand = (COS2_TH[None, :] / denom) @ TH_W
        # Constant: (2/pi) * 2*sqrt(2) * (1-a) * (1/sqrt(1-a) wait: let's double check power of (1-a)!)
        # sqrt(2S - t) = sqrt(2*(1-a))*cos(th)
        # dS = -2*(1-a)*sin(th)*cos(th) dth
        # sqrt(1-S^2) = sqrt(1-a)*sin(th)*sqrt(2 - (1-a)*sin^2(th))
        # Ratio = 2*sqrt(2)*(1-a)*cos^2(th) / (S^2 * sqrt(2 - (1-a)*sin^2(th)))!
        out[mask] = (4.0 * math.sqrt(2.0) / math.pi) * (1.0 - a) * integrand
    return float(out[0]) if np.ndim(t) == 0 else out


def K_scalar(t):
    return K_vec(t) if 0.0 < t < 2.0 else 0.0


def N_integral(d, gamma, x):
    """Exact integral N_d(x) = int_x^{2-d} g^{1/2-gamma} K(g+d) dg.
    Handles integrable singularity g^{-1/2} if x=0 and gamma=1 (here gamma <= -0.5, so p >= 1!).
    For x near 0, K(g) ~ 2/sqrt(g) so g^p K(g) ~ 2 g^{p-1/2} = 2 g^{-gamma}, smooth for gamma=-1,-2;
    use substitution g = x + (2-d-x) * s^2 for d=0 to kill any sqrt(g) kink at g=0!
    """
    hi = 2.0 - d
    if x >= hi:
        return 0.0
    p = 0.5 - gamma
    # Split into sub-intervals in log-space or s^2 to achieve ~1e-15 accuracy
    if d == 0.0:
        # g = x + (hi - x) * s^2 => dg = 2*(hi-x)*s ds
        s = S96
        w = W96
        g = x + (hi - x) * (s * s)
        # Avoid g=0 exact point (S96 in (0,1))
        vals = (g ** p) * K_vec(g) * (2.0 * (hi - x) * s)
        # Refine near hi using another 96-pt? Actually integrand has (2-g) at hi (smooth!)
        return float(np.sum(vals * w))
    else:
        # Split [x, hi] at geometric points if x < 0.01*hi, else direct 96-pt GL
        if x < 0.05 * hi:
            pts = [x]
            cur = max(x, 1e-6)
            while cur < 0.1 * hi:
                if cur > x:
                    pts.append(cur)
                cur *= 3.0
            pts.append(hi)
        else:
            pts = [x, hi]
        tot = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            g = a + (b - a) * S96
            tot += float(np.sum((g ** p) * K_vec(g + d) * W96)) * (b - a)
        return tot


def N0_exact(gamma):
    k = -1.0 - gamma
    c = 0.5 * (1.0 - gamma)
    bs = 0.5 * special.beta(c, 0.5)
    return bs * (2.0 ** k) * special.beta(2.5 + k, 1.5) / special.beta(2.5, 1.5)


def Td(x, d, gamma, n0_val=None):
    if x >= 2.0 - d:
        return 0.0
    num = N_integral(d, gamma, x)
    den = N_integral(0.0, gamma, x) if x > 0.0 else (n0_val if n0_val is not None else N0_exact(gamma))
    return num / den


def fd(g, d):
    if g <= 0.0 or g >= 2.0 - d:
        return 0.0
    return K_scalar(g + d) / K_scalar(g)


def solve_table1_row(gamma, u_thresh):
    d = u_thresh * u_thresh
    n0 = N0_exact(gamma)
    nd0 = N_integral(d, gamma, 0.0)
    t0 = nd0 / n0
    # Find peak x* where Td(x) = fd(x)
    def diff(x):
        return fd(x, d) - Td(x, d, gamma, n0)
    # Bracket peak: scan log grid
    xs = np.geomspace(1e-6, min(0.5, 0.99 * (2.0 - d)), 80)
    vals = [diff(float(x)) for x in xs]
    a_br = b_br = None
    for i in range(len(xs) - 1):
        if vals[i] < 0.0 and vals[i + 1] > 0.0:
            a_br, b_br = float(xs[i]), float(xs[i + 1])
            break
    x_star = optimize.brentq(diff, a_br, b_br, xtol=1e-13, rtol=1e-12)
    t_star = Td(x_star, d, gamma, n0)
    rel_rise = (t_star - t0) / t0
    # Also compute crossback via stable subtracted integral ratio (from proof.md Sec 2):
    # Wait: near peak, (t_star - t0)/t0 can suffer minor cancellation when ~1e-12!
    # So compute stable delta using N_d(0) - N_d(x) = int_0^x g^p K(g+d) dg directly!
    p = 0.5 - gamma
    def N_left(dd, xx):
        if xx <= 0.0:
            return 0.0
        if dd == 0.0:
            s = S96
            g = xx * (s * s)
            return float(np.sum((g ** p) * K_vec(g) * (2.0 * xx * s) * W96))
        g = xx * S96
        return float(np.sum((g ** p) * K_vec(g + dd) * W96)) * xx
    a_del = N_left(d, x_star) / nd0
    b_del = N_left(0.0, x_star) / n0
    rel_rise_stable = (b_del - a_del) / (1.0 - b_del)
    # Find return-to-baseline x_ret > x_star where Td(x_ret) = t0
    # Equivalently, a_del(x) == b_del(x)!
    def ret_eq(x):
        return N_left(d, x) / nd0 - N_left(0.0, x) / n0
    lo_r = x_star * 1.01
    hi_r = min(1.99 * x_star, 0.99 * (2.0 - d))
    while ret_eq(hi_r) < 0.0:
        hi_r = min(hi_r * 1.5, 0.999 * (2.0 - d))
    x_ret = optimize.brentq(ret_eq, lo_r, hi_r, xtol=1e-13, rtol=1e-12)
    return {
        "gamma": gamma,
        "u": u_thresh,
        "t0": t0,
        "x_star": x_star,
        "rel_rise": rel_rise_stable,
        "rel_rise_direct": rel_rise,
        "x_ret": x_ret,
    }


def check_log_concavity():
    """Numerically check d^2/dg^2 log f_d(g) < 0 on interior grid for d=1 and d=1.44."""
    results = {}
    for d in (1.0, 1.44):
        hi = 2.0 - d
        gs = np.geomspace(1e-4, hi - 1e-4, 200)
        # Also include points close to hi
        gs = np.unique(np.concatenate([gs, np.linspace(0.01, hi - 1e-4, 150)]))
        max_d2 = -1e300
        for g in gs:
            h = min(1e-5, 0.2 * g, 0.2 * (hi - g))
            lp = math.log(fd(g + h, d))
            l0 = math.log(fd(g, d))
            lm = math.log(fd(g - h, d))
            d2 = (lp - 2.0 * l0 + lm) / (h * h)
            if d2 > max_d2:
                max_d2 = d2
        results[d] = max_d2
    return results


def check_truncated_upper_bounds():
    """Section 6 geometric upper bounds on relative rise for e <= 0.999 across (gamma, d)."""
    out_table = []
    far_table = []
    for gamma in (-0.5, -1.0, -1.5, -2.0):
        k = -1.0 - gamma
        p = 0.5 - gamma
        c = 0.5 * (1.0 - gamma)
        bs = 0.5 * special.beta(c, 0.5)
        C_del = B_TRUNC * bs * max(1.0, 2.0 ** k)
        n0_tot = N0_exact(gamma)
        for u_th in (1.0, 1.2):
            d = u_th * u_th
            H = 2.0 - d
            sqrt_d = u_th
            def L_bound(g):
                t = B_TRUNC / (g * (2.0 - g))
                rad = math.sqrt(max(0.0, 1.0 - t))
                return (2.0 * B_TRUNC / (math.pi * sqrt_d)) * math.acos((g + d) / 2.0) / (g * (1.0 + rad))
            def P_bound(g):
                return 1.0 - (2.0 / math.pi) * math.asin(math.sqrt(min(1.0, B_TRUNC / (g * d))))
            # 1. Far-end x >= 0.5 upper bound
            Q = (N_integral(d, gamma, 0.0) - 2.0 * B_TRUNC * math.acos(d / 2.0) * (H ** p) / (math.pi * p * sqrt_d)) / n0_tot
            n0_H = N_integral(0.0, gamma, H)
            far_ratio = (Td(0.5, d, gamma, n0_tot) / Q) * (n0_H / (n0_H - C_del))
            far_table.append((gamma, u_th, Q, far_ratio))

            # 2. Integrate positive part of log-derivative upper bound on (0, H)
            F = n0_H - C_del
            assert F > 0.0
            r = 15.0 * H / 16.0
            assert (H ** p) * (H - r) * K_scalar(r) < P_bound(r) * F
            w_pt = 1.0 / 12.0 if d == 1.0 else 1.0 / 64.0
            h0 = w_pt / 1024.0
            log_ub = 2.0 * (h0 ** (p + 0.5)) / ((p + 0.5) * (N_integral(0.0, gamma, h0) - C_del))

            # Cache N0, Nd evaluations on recursive intervals [l, h]
            stack = [(h0, w_pt), (w_pt, r)]
            # Memoize N0, Nd values so recursion is blazing fast (<0.5s total)
            n0_cache = {}
            nd_cache = {}
            def get_n0(x):
                if x not in n0_cache: n0_cache[x] = N_integral(0.0, gamma, x)
                return n0_cache[x]
            def get_nd(x):
                if x not in nd_cache: nd_cache[x] = N_integral(d, gamma, x)
                return nd_cache[x]
            while stack:
                l, h = stack.pop()
                kl = K_scalar(l)
                khd = K_scalar(h + d)
                v_lb = max(P_bound(l) * khd, khd - L_bound(l))
                ub = kl / (get_n0(h) - C_del) - v_lb / get_nd(l)
                if ub <= 0.0:
                    continue
                if h <= w_pt and (h - l) <= h0:
                    log_ub += ub * (h ** (p + 1.0) - l ** (p + 1.0)) / (p + 1.0)
                elif (h - l) <= 1e-5 * max(l, 1e-3):
                    log_ub += ub * (h ** (p + 1.0) - l ** (p + 1.0)) / (p + 1.0)
                else:
                    m = 0.5 * (l + h)
                    stack.append((m, h))
                    stack.append((l, m))
            out_table.append((gamma, u_th, math.expm1(log_ub)))
    return out_table, far_table


def check_truncated_angles_controls():
    """Independent direct angular integration (proof.md Sec 6) for gamma=-0.5:
      x=0.05, u>1  -> ~+0.30435%
      x=0.0075, u>1.2 -> ~+0.02303%
    Using exact radial denominator for e <= 0.999 and 2D/3D Gauss-Legendre integration.
    """
    gamma = -0.5
    p = 0.5 - gamma  # 1.0
    def rad_pdf(R):
        # Unnormalized (2/pi) * R^{-gamma} * sqrt((R - 0.001)*(1.999 - R))
        if R <= 0.001 or R >= 1.999:
            return 0.0
        return (2.0 / math.pi) * (R ** (-gamma)) * math.sqrt((R - 0.001) * (1.999 - R))
    # Integrate R = 0.001 + 1.998 * sin^2(th) for smooth denominator
    R_grid = 0.001 + 1.998 * SIN2_TH
    dR_dth = 1.998 * 2.0 * SIN_TH * COS_TH
    # Denominator at x: int_{0.001}^{1.999} rad_pdf(R) * (1 - I_{min(1, (x/R)^2)}(c, 1/2)) dR
    c = 0.5 * (1.0 - gamma)
    bs = 0.5 * special.beta(c, 0.5)
    def den_star(x):
        y = np.minimum(1.0, (x / R_grid) ** 2)
        kept = 1.0 - special.betainc(c, 0.5, y)
        return bs * float(np.sum(np.array([rad_pdf(r) for r in R_grid]) * kept * dR_dth * TH_W))

    # Numerator integrand at fixed g: integrate over th_S = arccos(S) in [0, arccos((g+d)/2)]
    # Wait: S = cos(phi_S), dS / sqrt(1-S^2) = -d(phi_S)
    # Full thermal density in (g, S, V) is (2/pi) * g^p * (1/S^2) d(phi_S) dV (V in [0,1])
    # Condition for e <= 0.999: |C*V + S*sqrt(1-V^2)*cos(phi)| <= q = sqrt(1 - b/(R*(2-R)))
    def retained_frac_phi(C, S, V, q):
        # Returns fraction of phi in [0, pi] satisfying |CV + S*sqrt(1-V^2)*cos(phi)| <= q
        sv = S * math.sqrt(max(0.0, 1.0 - V * V))
        if sv <= 0.0:
            return 1.0 if abs(C * V) <= q else 0.0
        lo = (-q - C * V) / sv
        hi = (q - C * V) / sv
        lo = max(-1.0, min(1.0, lo))
        hi = max(-1.0, min(1.0, hi))
        if hi <= lo:
            return 0.0
        return (math.acos(lo) - math.acos(hi)) / math.pi

    gx32, gw32 = np.polynomial.legendre.leggauss(32)
    s32 = 0.5 * (gx32 + 1.0)
    w32 = 0.5 * gw32
    def num_integrand(g, d):
        if g <= 0.0 or g >= 2.0 - d:
            return 0.0
        s_lo = 0.5 * (g + d)
        phi_hi = math.acos(max(-1.0, min(1.0, s_lo)))
        if phi_hi <= 0.0:
            return 0.0
        tot = 0.0
        for si, wi in zip(s32, w32):
            phi_s = phi_hi * si
            S = math.cos(phi_s)
            C = math.sin(phi_s)
            R = g / S
            if R <= 0.001 or R >= 1.999:
                continue
            r2 = R * (2.0 - R)
            if r2 <= B_TRUNC:
                continue
            q = math.sqrt(1.0 - B_TRUNC / r2)
            vmax = math.sqrt(max(0.0, 1.0 - d / (2.0 * S - g)))
            if vmax <= 0.0:
                continue
            # Split V integration at kinks +- C*q +- S*sqrt(1-q^2)
            sq = math.sqrt(max(0.0, 1.0 - q * q))
            kinks = sorted({0.0, vmax} | {v for v in (C * q + S * sq, C * q - S * sq, -C * q + S * sq, -C * q - S * sq) if 0.0 < v < vmax})
            iv = 0.0
            for va, vb in zip(kinks[:-1], kinks[1:]):
                for sj, wj in zip(s32, w32):
                    V = va + (vb - va) * sj
                    iv += retained_frac_phi(C, S, V, q) * wj * (vb - va)
            tot += (math.sqrt(2.0 * S - g) * iv / (S * S)) * wi * phi_hi
        return (2.0 / math.pi) * (g ** p) * tot

    # Compute (b - a)/(1 - b) for exact cancellation-free rise!
    out = []
    for d, x_test in ((1.0, 0.05), (1.44, 0.0075)):
        # Integrate num_integrand on [0, x_test] and [x_test, 2-d]
        def num_seg(a, b, nseg=2):
            edges = np.linspace(a, b, nseg + 1)
            acc = 0.0
            for ea, eb in zip(edges[:-1], edges[1:]):
                for sg, wg in zip(s32, w32):
                    acc += num_integrand(ea + (eb - ea) * sg, d) * wg * (eb - ea)
            return acc
        g_min = 0.0005 * d / 0.9995
        # Cluster segments logarithmically near the R=0.001 cutoff (g ~ 0.001)
        left_edges = sorted({g_min, x_test} | {e for e in (0.001, 0.0015, 0.002, 0.004, 0.01, 0.025) if g_min < e < x_test})
        n_del = 0.0
        for ea, eb in zip(left_edges[:-1], left_edges[1:]):
            n_del += num_seg(ea, eb, nseg=1)
        n_rem = num_seg(x_test, 2.0 - d, nseg=6)
        a_frac = n_del / (n_del + n_rem)
        d0 = den_star(0.0)
        dx = den_star(x_test)
        b_frac = (d0 - dx) / d0
        rise = (b_frac - a_frac) / (1.0 - b_frac)
        out.append((math.sqrt(d), x_test, rise, n_del + n_rem, d0))
    return out


def check_bounds_csv(base_dir):
    """Independently compute ALL 96 rows of bounds.csv via exact R = 1 - e0*Y distribution."""
    path = os.path.join(base_dir, "bounds.csv")
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    def sf_Y(fval, alpha):
        """P(Y >= fval) for fval in (0, 1), Y = (e/e0) cos E."""
        if fval <= 0.0:
            return 1.0 - sf_Y(-fval, alpha) if fval < 0.0 else 0.5
        if fval >= 1.0:
            return 0.0
        if alpha == 0.0:
            J = math.acosh(1.0 / fval)
        elif alpha == 1.0:
            J = math.sqrt(1.0 - fval * fval)
        else:
            z = 1.0 - fval * fval
            J = math.sqrt(z) * float(special.hyp2f1(0.5 * (1.0 - alpha), 1.0, 1.5, z))
        return (math.acos(fval) - fval * J) / math.pi

    def pdf_Y(y, alpha):
        # Differentiating sf_Y is messy; integrate by parts!
        # E[g(R)] = g(1 - e0) + int_{1-e0}^{1+e0} g'(R) * P(R' >= R) dR
        # Wait: P(R >= r) = P(Y <= (1-r)/e0) = 1 - P(Y >= (1-r)/e0).
        return None

    # Use integration by parts on R in [1 - e0, 1 + e0]:
    # Better: use fine quadrature directly over y in [-1, 1] via CDF differences on 2048 cos-clustered nodes!
    th = np.linspace(0.0, math.pi, 2049)
    y_nodes = -np.cos(th)  # -1 .. +1, clustered at endpoints!
    R_nodes = 1.0 - E0 * y_nodes  # 1+e0 .. 1-e0 (decreasing)
    R_nodes = R_nodes[::-1]       # increasing: 0.001 .. 1.999
    y_inc = ((1.0 - R_nodes) / E0) # decreasing: +1 .. -1
    R_mid = 0.5 * (R_nodes[:-1] + R_nodes[1:])

    cdf_by_model = {}
    for alpha_str, alpha in (("0", 0.0), ("1", 1.0), ("1.32", 1.32)):
        # P(R <= R_k) = P(Y >= y_k)
        F_R = np.array([sf_Y(float(yv), alpha) for yv in y_inc])
        probs = np.diff(F_R)
        assert abs(probs.sum() - 1.0) < 1e-12
        cdf_by_model[alpha_str] = probs

    n_ok_eps = 0
    n_ok_rad = 0
    max_eps_err = 0.0
    max_rad_err = 0.0
    max_eps_x001 = 0.0
    for r in rows:
        m = r["model"]
        g = float(r["gamma"])
        x = float(r["x"])
        c = 0.5 * (1.0 - g)
        if m == "circle":
            L = 1.0
            eps = float(special.betainc(c, 0.5, min(1.0, x * x)))
        else:
            probs = cdf_by_model[m]
            w_den = R_mid ** (-g)
            L = float(np.sum(probs * w_den))
            y_arg = np.minimum(1.0, (x / R_mid) ** 2)
            num = float(np.sum(probs * w_den * special.betainc(c, 0.5, y_arg)))
            eps = num / L
        elo, ehi = float(r["eps_lo"]), float(r["eps_hi"])
        rlo, rhi = float(r["radial_lo"]), float(r["radial_hi"])
        tol = 5e-7 if m != "circle" else 1e-14
        if elo - tol <= eps <= ehi + tol:
            n_ok_eps += 1
        max_eps_err = max(max_eps_err, max(0.0, elo - eps, eps - ehi))
        if rlo - tol <= L <= rhi + tol:
            n_ok_rad += 1
        max_rad_err = max(max_rad_err, max(0.0, rlo - L, L - rhi))
        if x <= 0.01:
            max_eps_x001 = max(max_eps_x001, eps)
    return {
        "total": len(rows),
        "n_ok_eps": n_ok_eps,
        "n_ok_rad": n_ok_rad,
        "max_eps_err": max_eps_err,
        "max_rad_err": max_rad_err,
        "max_eps_x001": max_eps_x001,
    }


def main():
    t0 = time.time()
    base_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join("problems", "wide-binaries", "files", "wide-cutoff")

    # 1. Section 1: Full thermal Table 1 + log-concavity + median + x=0.5 drop
    print("== 1. Full thermal f(e)=2e: Table 1 (8 rows), N0(0), log-concavity, median ==")
    for g in (-0.5, -1.0, -1.5, -2.0):
        n0_num = N_integral(0.0, g, 0.0)
        n0_ana = N0_exact(g)
        print(f"  N0(gamma={g:4.1f}): num={n0_num:.12f}, exact={n0_ana:.12f}, rel_err={abs(n0_num-n0_ana)/n0_ana:.2e}")
    print("  Table 1:")
    t1 = []
    for u_th in (1.0, 1.2):
        for g in (-0.5, -1.0, -1.5, -2.0):
            row = solve_table1_row(g, u_th)
            t1.append(row)
            print(f"    gamma={g:4.1f}, u>{u_th:.1f}: T0={row['t0']:.6f}, x*={row['x_star']:.6f}, "
                  f"rise={row['rel_rise']:.6e}, x_ret={row['x_ret']:.6f}")
    # Check a_max/a_min for gamma=-0.5: 2 / x*
    print(f"  a_max/a_min (gamma=-0.5): u>1 -> {2.0/t1[0]['x_star']:.2f}, u>1.2 -> {2.0/t1[4]['x_star']:.2f}")
    print(f"  gamma=-1, u>1 at x=0.5: Td={Td(0.5, 1.0, -1.0):.6f} (4.5519% ref)")
    lc = check_log_concavity()
    print(f"  Strict log-concavity max d^2/dg^2 log f_d(g): d=1 -> {lc[1.0]:.4e}, d=1.44 -> {lc[1.44]:.4e}")
    # Median for gamma=-0.5
    n0_m = N0_exact(-0.5)
    med0 = optimize.brentq(lambda z: N_integral(z * z, -0.5, 0.0) / n0_m - 0.5, 0.4, 0.8, xtol=1e-12)
    def peak_minus_half(z):
        d = z * z
        xs = np.geomspace(0.05, 0.6, 40)
        vals = [Td(float(x), d, -0.5, n0_m) for x in xs]
        idx = int(np.argmax(vals))
        lo = float(xs[max(0, idx - 1)])
        hi = float(xs[min(len(xs) - 1, idx + 1)])
        res = optimize.minimize_scalar(lambda x: -Td(x, d, -0.5, n0_m), bounds=(lo, hi), method="bounded", options={"xatol": 1e-10})
        return -res.fun - 0.5
    med_max = optimize.brentq(peak_minus_half, 0.565, 0.58, xtol=1e-9)
    print(f"  gamma=-0.5 median: untruncated={med0:.6f}, global max={med_max:.7f} (in [0.5710744, 0.5710745]: {0.5710744 <= med_max <= 0.5710745})")

    # 2. Section 2: Truncated thermal e <= 0.999
    print("\n== 2. Truncated thermal e <= 0.999: upper-bound table, x>=0.5, floating-point controls ==")
    ub_tab, far_tab = check_truncated_upper_bounds()
    for g, u, val in ub_tab:
        print(f"  UB gamma={g:4.1f}, u>{u:.1f}: rise <= {val:.6e}")
    for g, u, Q, fr in far_tab:
        print(f"  x>=0.5 gamma={g:4.1f}, u>{u:.1f}: Q={Q:.6f}, ratio <= {100*fr:.2f}%")
    ang_ctrls = check_truncated_angles_controls()
    for u, x, rise, nd, d0 in ang_ctrls:
        print(f"  Direct angular gamma=-0.5, u>{u:.1f}, x={x}: rise={100*rise:.5f}% (T0={nd/d0:.6f})")

    # 3. Section 3: bounds.csv all 96 rows
    print("\n== 3. bounds.csv (all 96 rows) ==")
    bc = check_bounds_csv(base_dir)
    print(f"  eps ok: {bc['n_ok_eps']}/{bc['total']} (max outside={bc['max_eps_err']:.3e})")
    print(f"  radial ok: {bc['n_ok_rad']}/{bc['total']} (max outside={bc['max_rad_err']:.3e})")
    print(f"  max eps for x<=0.01 across all 16 models: {bc['max_eps_x001']:.6f} (< 0.001169: {bc['max_eps_x001'] < 0.001169})")
    circ_exact = 1.0 / 3.0 - math.sqrt(3.0) / (2.0 * math.pi)
    circ_09 = float(special.betainc(1.5, 0.5, 0.81))
    print(f"  Circular gamma=-2: x=0.5 exact={circ_exact:.12f}, x=0.9={100*circ_09:.4f}%")
    # Full thermal gamma=-1, x=0.1
    n0_1 = N0_exact(-1.0)
    eps_th = 1.0 - N_integral(0.0, -1.0, 0.1) / n0_1
    drop_u1 = Td(0.0, 1.0, -1.0, n0_1) - Td(0.1, 1.0, -1.0, n0_1)
    print(f"  Full thermal gamma=-1, x=0.1: eps={eps_th:.6f}, actual u>1 drop={drop_u1:.6f}")

    # 4. Section 4: Step counterexample & exponential tapering test
    print("\n== 4. Step counterexample & concave exponential tapering ==")
    t_s1 = N_integral(1.0, -1.0, 1e-3) / (999.0 * N_integral(0.0, -1.0, 1.0) + N_integral(0.0, -1.0, 1e-3))
    t_s2 = N_integral(1.0, -1.0, 2e-3) / (999.0 * N_integral(0.0, -1.0, 2.0) + N_integral(0.0, -1.0, 2e-3))
    print(f"  Step counterexample: s=1 -> {t_s1:.10f}, s=2 -> {t_s2:.10f}, ratio={t_s2/t_s1:.2f} (in (484,485): {484 < t_s2/t_s1 < 485})")
    # Concave tapering h(a) = exp(-a/a0) with a0=1, gamma=-0.5, d=1
    # Weight in g is g^p * K(g) * exp(-s/g)
    p = 1.0  # 0.5 - (-0.5)
    t0_tap = Td(0.0, 1.0, -0.5)
    def Td_exp(s):
        # g = 2*u^2 for den, g = 1*u for num
        gn = S96
        gd = 2.0 * S96
        num = float(np.sum((gn ** p) * K_vec(gn + 1.0) * np.exp(-s / gn) * W96))
        den = float(np.sum((gd ** p) * K_vec(gd) * np.exp(-s / gd) * W96)) * 2.0
        return num / den if den > 0 else 0.0
    s_grid = np.geomspace(1e-4, 1.0, 40)
    tap_vals = [Td_exp(float(s)) for s in s_grid]
    tap_max_ratio = max(tap_vals) / t0_tap
    tap_s_max = float(s_grid[int(np.argmax(tap_vals))])
    print(f"  Exp tapering h(a)=exp(-a) (gamma=-0.5, d=1): max T(s)/T(0)={tap_max_ratio:.6f} at s={tap_s_max:.5f} (<= 1.002938: {tap_max_ratio <= 1.002938})")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    class Tee:
        def __init__(self, orig, buf):
            self.orig, self.buf = orig, buf
        def write(self, s):
            self.buf.write(s)
            self.orig.write(s)
            self.orig.flush()
        def flush(self):
            self.orig.flush()

    buf = io.StringIO()
    old_stdout = sys.stdout
    if hasattr(old_stdout, "reconfigure"):
        old_stdout.reconfigure(encoding="utf-8", errors="replace")
    try:
        sys.stdout = Tee(old_stdout, buf)
        main()
    finally:
        sys.stdout = old_stdout
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output.txt")
    with open(out_file, "w", encoding="utf-8", newline="\n") as fout:
        fout.write(buf.getvalue())
