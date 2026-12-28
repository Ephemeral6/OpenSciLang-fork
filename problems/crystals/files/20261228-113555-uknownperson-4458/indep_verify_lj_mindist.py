#!/usr/bin/env python3
"""Independent exact rational verifier for LJ minimal-distance certificates,
local lower bound L(d) certificates, and the 556-point single-endpoint witness.

Written from scratch without running or importing the original author's scripts.
Uses only Python standard library (fractions, json, math, sys, time) for all proofs.
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

# Certified rational bounds on pi (verified against known expansion:
# pi = 3.141592653589793238462643383279502884197...)
PI_LO = Fraction(3141592653589793, 10**15)
PI_HI = Fraction(3141592653589794, 10**15)

# Shell discretization parameters stated in the record
SHELL_DR = Fraction(1, 50)
T0 = Fraction(6, 1)


def frac(x):
    if isinstance(x, Fraction):
        return x
    return Fraction(str(x))


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i, c in enumerate(a):
        res[i] += c
    for i, c in enumerate(b):
        res[i] += c
    return res


def poly_mul(a, b):
    if not a or not b:
        return [Fraction(0)]
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                if cb:
                    res[i + j] += ca * cb
    return res


def poly_pow(p, k):
    res = [Fraction(1)]
    for _ in range(k):
        res = poly_mul(res, p)
    return res


def poly_eval(p, x):
    val = Fraction(0)
    for c in reversed(p):
        val = val * x + c
    return val


def poly_shift_scale(p, lo, hi):
    """Return polynomial q(t) = p(lo + (hi - lo) * t) for t in [0, 1]."""
    w = hi - lo
    # Use Horner's method with linear polynomial [lo, w]
    lin = [lo, w]
    q = [Fraction(0)]
    for c in reversed(p):
        q = poly_add(poly_mul(q, lin), [c])
    return q


def power_to_bernstein(q):
    """Convert q(t) = sum_{k=0}^d q_k t^k on [0, 1] to Bernstein coefficients b_i.
    Formula: b_i = sum_{k=0}^i q_k * C(i, k) / C(d, k).
    """
    d = len(q) - 1
    while d > 0 and q[d] == 0:
        d -= 1
    q = q[: d + 1]
    if d == 0:
        return [q[0]]
    # Precompute binomials C(n, k)
    denom = [math.comb(d, k) for k in range(d + 1)]
    b = []
    for i in range(d + 1):
        s = Fraction(0)
        for k in range(i + 1):
            if q[k]:
                s += q[k] * Fraction(math.comb(i, k), denom[k])
        b.append(s)
    return b


def bernstein_split_half(b):
    """De Casteljau subdivision of Bernstein polynomial at t = 1/2."""
    n = len(b)
    work = list(b)
    left = [work[0]]
    right = [work[-1]]
    half = Fraction(1, 2)
    for level in range(1, n):
        work = [(work[i] + work[i + 1]) * half for i in range(n - level)]
        left.append(work[0])
        right.append(work[-1])
    right.reverse()
    return left, right


def bernstein_nonneg_from_coeffs(b, max_depth=8, depth=0):
    """Return True if b(t) >= 0 on [0, 1] is certified by Bernstein positivity."""
    if min(b) >= 0:
        return True
    # Quick endpoint check: if either endpoint is strictly negative, polynomial is negative!
    if b[0] < 0 or b[-1] < 0:
        return False
    if depth >= max_depth:
        return False
    left, right = bernstein_split_half(b)
    return bernstein_nonneg_from_coeffs(left, max_depth, depth + 1) and bernstein_nonneg_from_coeffs(
        right, max_depth, depth + 1
    )


def cert_poly_nonneg(p, lo, hi, max_depth=8):
    q = poly_shift_scale(p, lo, hi)
    b = power_to_bernstein(q)
    return bernstein_nonneg_from_coeffs(b, max_depth=max_depth)


def bernstein_min_bound(b, depth=6):
    """Return a certified lower bound on min_{t in [0,1]} b(t) using subdivision."""
    if depth <= 0 or len(b) == 1:
        return min(b)
    left, right = bernstein_split_half(b)
    return min(bernstein_min_bound(left, depth - 1), bernstein_min_bound(right, depth - 1))


def W_poly(u_poly, R2):
    """Antiderivative W(u) = int (R^2 - u^2)^2 du = R^4 u - (2/3) R^2 u^3 + (1/5) u^5."""
    u2 = poly_mul(u_poly, u_poly)
    u3 = poly_mul(u2, u_poly)
    u5 = poly_mul(u3, u2)
    res = [R2 * R2 * c for c in u_poly]
    res = poly_add(res, [Fraction(-2, 3) * R2 * c for c in u3])
    res = poly_add(res, [Fraction(1, 5) * c for c in u5])
    return res


def X_poly(u_poly, R2):
    """Antiderivative X(u) = int u (R^2 - u^2)^2 du = -(R^2 - u^2)^3 / 6."""
    u2 = poly_mul(u_poly, u_poly)
    diff = poly_add([R2], [-c for c in u2])
    d3 = poly_pow(diff, 3)
    return [Fraction(-1, 6) * c for c in d3]


def active_shell_poly_on_interval(shells, R, lo, hi):
    """Compute exact polynomial P(r) = (r / (2 pi)) * F_shell(r) on [lo, hi],
    assuming lo >= R and no breakpoint s_k +/- R lies strictly inside (lo, hi).
    shells: list of (s1, s2, weight) with weight > 0.
    """
    mid = (lo + hi) * Fraction(1, 2)
    R2 = R * R
    inv4R2 = Fraction(1, 4) / R2
    # Evaluate P(r) = sum_k w_k * inv4R2 * [ r*(W(u2) - W(u1)) + (X(u2) - X(u1)) ]
    # Notice u1(r) = max(s1 - r, -R), u2(r) = min(s2 - r, R)
    P = [Fraction(0)]
    for s1, s2, w in shells:
        # Check overlap at midpoint
        u1_mid = max(s1 - mid, -R)
        u2_mid = min(s2 - mid, R)
        if u1_mid >= u2_mid:
            continue
        # On (lo, hi), since no s_k +/- R is inside, the max/min switches are fixed!
        if s1 - mid > -R:
            u1_p = [s1, Fraction(-1)]
        else:
            u1_p = [-R]
        if s2 - mid < R:
            u2_p = [s2, Fraction(-1)]
        else:
            u2_p = [R]
        dW = poly_add(W_poly(u2_p, R2), [-c for c in W_poly(u1_p, R2)])
        dX = poly_add(X_poly(u2_p, R2), [-c for c in X_poly(u1_p, R2)])
        rdW = [Fraction(0)] + dW  # multiply by r
        term = poly_add(rdW, dX)
        scale = w * inv4R2
        P = poly_add(P, [scale * c for c in term])
    return P


def integral_psi_upper(shells, c):
    """Exact upper bound on int_{R^3} psi(y) dy = sum w_k * (4pi/3)(s2^3 - s1^3) + c * (4pi/3) / T0^3."""
    vol_shells = sum(w * (s2**3 - s1**3) for s1, s2, w in shells) * Fraction(4, 3)
    vol_tail = c * Fraction(4, 3) / (T0**3)
    return PI_HI * (vol_shells + vol_tail)


def F0_lower(shells, R):
    """Exact lower bound on F(0) = sum w_k * int_{s1}^{min(s2, R)} 4 pi s^2 (1 - s^2/R^2) ds.
    Tail starts at T0 = 6 > R, so contributes 0.
    """
    R2 = R * R
    total = Fraction(0)
    for s1, s2, w in shells:
        if s1 >= R:
            continue
        a = s1
        b = min(s2, R)
        # int_a^b (s^2 - s^4/R^2) ds = (b^3 - a^3)/3 - (b^5 - a^5)/(5 R^2)
        val = (b**3 - a**3) / 3 - (b**5 - a**5) / (5 * R2)
        total += 4 * w * val
    return PI_LO * total


def verify_certificate(cert, idx=0, verbose=True):
    mode = cert["mode"]
    R = frac(cert["R"])
    den = int(cert["den"])
    psi_raw = cert["psi"]
    c = frac(cert["c"])

    assert R > 0 and R < T0
    shells = []
    for k, val in enumerate(psi_raw):
        assert val >= 0
        if val > 0:
            s1 = k * SHELL_DR
            s2 = (k + 1) * SHELL_DR
            shells.append((s1, s2, Fraction(val, den)))
    t_end = len(psi_raw) * SHELL_DR
    assert t_end >= T0 + R, f"psi covers only to {t_end}, need >= {T0 + R}"

    # Check tail constant c >= 15 / (4 pi R^3) <=> 4 pi_lo R^3 c >= 15
    tail_lhs = 4 * PI_LO * (R**3) * c
    tail_ok = tail_lhs >= 15
    if not tail_ok:
        return {"ok": False, "reason": f"tail constant too small: 4*pi_lo*R^3*c = {float(tail_lhs):.12f} < 15"}

    # Check positivity constraint on [r_lo, T0 + R]
    if mode == "scaled":
        r_lo = Fraction(1, 1)
    elif mode == "main":
        r_lo = Fraction(89, 100)
        assert r_lo**6 < Fraction(1, 2), "r_lo must be below 2^(-1/6)"
    elif mode == "local":
        d = frac(cert["d"])
        r_lo = max(d, Fraction(89, 100))
    else:
        raise ValueError(f"unknown mode: {mode}")

    r_hi = T0 + R
    # Collect breakpoints
    bps = {r_lo, r_hi}
    for s1, s2, _ in shells:
        for s in (s1, s2):
            for bp in (s - R, s + R):
                if r_lo < bp < r_hi:
                    bps.add(bp)
    # Also include breakpoints for min F interval if main mode
    alpha_lo = None
    beta = None
    if mode == "main":
        alpha_lo = frac(cert["alpha_lo"])
        beta = frac(cert["beta"])
        assert alpha_lo > R, "alpha_lo must exceed R"
        assert alpha_lo**2 <= 2 * R * R, f"alpha_lo={float(alpha_lo)} must satisfy alpha_lo <= R*sqrt(2)"
        assert beta > alpha_lo
        bps.add(alpha_lo)
        bps.add(beta)
        for s1, s2, _ in shells:
            for s in (s1, s2):
                for bp in (s - R, s + R):
                    if alpha_lo < bp < beta:
                        bps.add(bp)

    sorted_bps = sorted(bps)
    # Verify positivity on every subinterval intersecting [r_lo, r_hi]
    pos_fails = []
    min_F_bound = None
    r11_minus_2r6_plus_1 = [Fraction(1)] + [Fraction(0)] * 5 + [Fraction(-2)] + [Fraction(0)] * 4 + [Fraction(1)]
    r5_coeff = [Fraction(0)] * 5 + [Fraction(1)]

    # Precompute active interval lists cleanly: do two passes or single pass
    for a, b in zip(sorted_bps[:-1], sorted_bps[1:]):
        if a >= r_hi or b <= r_lo:
            continue
        P = active_shell_poly_on_interval(shells, R, a, b)
        if mode == "scaled":
            # 2 * PI_LO * P(r) * r^5 - 2 >= 0
            poly = poly_add([2 * PI_LO * x for x in poly_mul(P, r5_coeff)], [Fraction(-2)])
        else:
            # 2 * PI_LO * P(r) * r^11 - 2 r^6 + 1 >= 0
            term1 = [2 * PI_LO * x for x in poly_mul(P, [Fraction(0)] * 11 + [Fraction(1)])]
            poly = poly_add(term1, [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(-2)])
        if not cert_poly_nonneg(poly, a, b, max_depth=8):
            pos_fails.append((float(a), float(b)))
            if len(pos_fails) >= 3:
                break

    if pos_fails:
        return {"ok": False, "reason": f"positivity failed on subintervals {pos_fails}"}

    # For main mode, certify min F(r) on [alpha_lo, beta]
    if mode == "main":
        min_F_bound = None
        for a, b in zip(sorted_bps[:-1], sorted_bps[1:]):
            if a >= beta or b <= alpha_lo:
                continue
            P = active_shell_poly_on_interval(shells, R, a, b)
            # Lower bound on F(r) = 2*pi*P(r)/r on [a, b]:
            # Convert 2*pi_lo*P(r) to Bernstein on [a,b], divide by r? Better:
            # First get approx min at endpoints/mid, then refine a certified m such that 2*pi_lo*P(r) - m*r >= 0
            samples = [2 * PI_LO * poly_eval(P, a + (b - a) * Fraction(j, 8)) / (a + (b - a) * Fraction(j, 8)) for j in range(9)]
            m_guess = min(samples)
            # Binary/backoff search for largest m certified by Bernstein
            m_hi = m_guess
            step = max(Fraction(1, 10**6), abs(m_guess) * Fraction(1, 10**4))
            m_lo = m_hi - step
            while not cert_poly_nonneg(poly_add([2 * PI_LO * x for x in P], [Fraction(0), -m_lo]), a, b, max_depth=8):
                step *= 2
                m_lo = m_hi - step
                if step > 10**6:
                    return {"ok": False, "reason": f"could not bound min F on [{float(a)}, {float(b)}]"}
            # Bisect 12 steps for tight certified lower bound
            for _ in range(12):
                mid = (m_lo + m_hi) * Fraction(1, 2)
                if cert_poly_nonneg(poly_add([2 * PI_LO * x for x in P], [Fraction(0), -mid]), a, b, max_depth=8):
                    m_lo = mid
                else:
                    m_hi = mid
            if min_F_bound is None or m_lo < min_F_bound:
                min_F_bound = m_lo

    int_psi_hi = integral_psi_upper(shells, c)
    f0_lo = F0_lower(shells, R)

    if mode == "scaled":
        # Compute exact lower bound on F(1) directly from the shell formula at r = 1
        # (since tail term is nonnegative, F(1) >= 2 * pi_lo * P(1) / 1)
        R2 = R * R
        inv4R2 = Fraction(1, 4) / R2
        p1_val = Fraction(0)
        for s1, s2, w in shells:
            u1 = max(s1 - Fraction(1), -R)
            u2 = min(s2 - Fraction(1), R)
            if u1 < u2:
                dW = poly_eval(W_poly([u2], R2), 0) - poly_eval(W_poly([u1], R2), 0)
                dX = poly_eval(X_poly([u2], R2), 0) - poly_eval(X_poly([u1], R2), 0)
                p1_val += w * inv4R2 * (dW + dX)
        f1_lo = 2 * PI_LO * p1_val
        assert f1_lo >= 2, f"F(1) lower bound {float(f1_lo)} < 2"
        S1_hi = int_psi_hi - f0_lo - f1_lo
        return {
            "ok": True,
            "mode": mode,
            "R": R,
            "int_psi_hi": int_psi_hi,
            "f0_lo": f0_lo,
            "f1_lo": f1_lo,
            "S1_hi": S1_hi,
            "n_shells": len(shells),
            "n_subintervals": len(sorted_bps) - 1,
        }
    elif mode == "main":
        bound_hi = int_psi_hi - f0_lo - min_F_bound
        V_beta_plus_1 = beta ** (-12) - 2 * beta ** (-6) + 1
        margin = V_beta_plus_1 - bound_hi
        if margin <= 0:
            return {
                "ok": False,
                "reason": f"margin <= 0: V(beta)+1 = {float(V_beta_plus_1):.12f}, bound_hi = {float(bound_hi):.12f}, margin = {float(margin):.12f}",
            }
        return {
            "ok": True,
            "mode": mode,
            "R": R,
            "alpha_lo": alpha_lo,
            "beta": beta,
            "min_F_lo": min_F_bound,
            "bound_hi": bound_hi,
            "V_beta_plus_1": V_beta_plus_1,
            "margin": margin,
            "n_shells": len(shells),
        }
    else:  # local
        L_lo = -(int_psi_hi - f0_lo)
        return {
            "ok": True,
            "mode": mode,
            "d": frac(cert["d"]),
            "R": R,
            "L_lo": L_lo,
            "L_half_lo": L_lo / 2,
            "n_shells": len(shells),
        }


def check_witness_exact(cfg_path, perturb=False):
    data = json.loads(Path(cfg_path).read_text(encoding="utf-8"))
    a = frac(data["a"])
    scale = int(data["scale"])
    # The JSON stores the 554 free points; x1 = (0, 0, 0) and x2 = (a, 0, 0) are implicit.
    # Use a common integer denominator L = scale * a.denominator so ALL 556 points are exact integers!
    a_num = a.numerator
    a_den = a.denominator
    L = scale * a_den
    pts = [
        [0, 0, 0],
        [a_num * scale, 0, 0],
    ] + [[int(c) * a_den for c in p] for p in data["points"]]
    if perturb:
        # Move x2 slightly closer to x1
        pts[1][0] -= 1
    n = len(pts)
    # Exact threshold on integer squared distances: |p_i - p_j|^2 >= (a * L)^2 = (a_num * scale)^2
    thresh = (a_num * scale) ** 2

    min_d2_int = None
    min_pair = None
    violations = 0
    for i in range(n):
        xi, yi, zi = pts[i]
        for j in range(i + 1, n):
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            dz = zi - pts[j][2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < thresh:
                violations += 1
            if min_d2_int is None or d2 < min_d2_int:
                min_d2_int = d2
                min_pair = (i, j)

    L2 = L * L
    def atom_energy(idx):
        xi, yi, zi = pts[idx]
        s6_inv = Fraction(0)
        s12_inv = Fraction(0)
        for j in range(n):
            if j == idx:
                continue
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            dz = zi - pts[j][2]
            d2_int = dx * dx + dy * dy + dz * dz
            inv_r2 = Fraction(L2, d2_int)
            inv_r6 = inv_r2 * inv_r2 * inv_r2
            s6_inv += inv_r6
            s12_inv += inv_r6 * inv_r6
        return s12_inv - 2 * s6_inv

    e0 = atom_energy(0)
    e1 = atom_energy(1)
    ratio = Fraction(min_d2_int, thresh)
    return {
        "n": n,
        "a": a,
        "scale": scale,
        "pairs_checked": n * (n - 1) // 2,
        "violations": violations,
        "min_pair": min_pair,
        "min_dist2_over_a2": ratio,
        "x_min_pair_0": [float(Fraction(c, L)) for c in pts[min_pair[0]]],
        "x_min_pair_1": [float(Fraction(c, L)) for c in pts[min_pair[1]]],
        "E_0": e0,
        "E_1": e1,
    }


def main():
    t_start = time.time()
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("problems/crystals/files/20261227-035722-gavinnull-7632")
    print(f"Independent exact verifier (Python {sys.version.split()[0]})")
    print(f"pi bounds: [{PI_LO}, {PI_HI}]")

    # 1. Cross-check exact shell convolution formula numerically against mpmath 3D integral
    try:
        from mpmath import mp
        mp.dps = 40
        R_t = Fraction(1, 2)
        s1_t, s2_t = Fraction(9, 10), Fraction(23, 25)
        max_rel_err = mp.mpf(0)
        for r_val in [Fraction(1, 2), Fraction(7, 10), Fraction(9, 10), Fraction(11, 10), Fraction(14, 10), Fraction(3, 2)]:
            P = active_shell_poly_on_interval([(s1_t, s2_t, Fraction(1))], R_t, r_val - Fraction(1, 10000), r_val + Fraction(1, 10000))
            val_poly = mp.mpf(2) * mp.pi * mp.mpf(poly_eval(P, r_val).numerator) / mp.mpf(poly_eval(P, r_val).denominator) / mp.mpf(r_val.numerator) * mp.mpf(r_val.denominator)
            # Independent spherical integral centered at origin:
            # F(r) = int_{s1}^{s2} 2*pi*s^2 ds int_{-1}^{1} max(0, 1 - (r^2 + s^2 - 2 r s t)/R^2) dt
            rf, Rf = mp.mpf(r_val.numerator)/r_val.denominator, mp.mpf(R_t.numerator)/R_t.denominator
            def inner_s(s):
                tmin = max(mp.mpf(-1), (rf*rf + s*s - Rf*Rf)/(2*rf*s))
                if tmin >= 1:
                    return mp.mpf(0)
                # int_{tmin}^1 (1 - (r^2+s^2)/R^2 + (2rs/R^2) t) dt
                A = 1 - (rf*rf + s*s)/(Rf*Rf)
                B = 2*rf*s/(Rf*Rf)
                return 2*mp.pi*s*s * (A*(1 - tmin) + B*(1 - tmin*tmin)/2)
            val_quad = mp.quad(inner_s, [mp.mpf(s1_t.numerator)/s1_t.denominator, mp.mpf(s2_t.numerator)/s2_t.denominator])
            if val_quad > 0:
                rel = abs(val_poly - val_quad) / val_quad
                if rel > max_rel_err:
                    max_rel_err = rel
            else:
                assert val_poly == 0
        print(f"\n[Convolution cross-check vs mpmath 40-dps quad] max relative error = {mp.nstr(max_rel_err, 6)}")
    except ImportError:
        print("\n[mpmath not installed; skipping quad cross-check]")

    # 2. Theorem 1: certs.json
    print("\n=== THEOREM 1: Minimal distance (certs.json) ===")
    certs = json.loads((base / "certs.json").read_text(encoding="utf-8"))["certs"]
    assert certs[0]["mode"] == "scaled"
    r_scaled = verify_certificate(certs[0], 0)
    assert r_scaled["ok"], r_scaled
    print(f"Scaled cert: R={r_scaled['R']} ({float(r_scaled['R']):.6f}), F(1)>={float(r_scaled['f1_lo']):.8f}, S1 <= {float(r_scaled['S1_hi']):.8f}, shells={r_scaled['n_shells']}")

    prev_beta = None
    prev_R = None
    for i, cert in enumerate(certs[1:], 1):
        res = verify_certificate(cert, i)
        assert res["ok"], f"cert {i} failed: {res}"
        if i == 1:
            bridge = 8 * (res["R"] ** 6) * (2 + r_scaled["S1_hi"])
            assert bridge < 1, f"scaling bridge failed: {float(bridge)}"
            print(f"  Scaling bridge: 8*R1^6*(2+S1) <= {float(bridge):.10f} < 1  [OK]")
            # Also check exact upper bound on a from scaling cert: a < (2+S1)^(-1/6)
        else:
            # Chain condition: 2*R_i^2 <= beta_{i-1}^2
            assert 2 * res["R"] * res["R"] <= prev_beta * prev_beta, f"gap between cert {i-1} and {i}"
        print(
            f"  Cert {i:2d}: R={float(res['R']):.6f}, [R*sqrt2, beta]=[{math.sqrt(2)*float(res['R']):.6f}, {float(res['beta']):.6f}], "
            f"bound<={float(res['bound_hi']):.6f}, V(beta)+1={float(res['V_beta_plus_1']):.6f}, margin={float(res['margin']):.6f}"
        )
        prev_beta = res["beta"]
        prev_R = res["R"]
    print(f"CERTIFIED THEOREM 1: minimal distance > {prev_beta} = {float(prev_beta):.12f}")

    # 3. Theorem 2: local.json
    print("\n=== THEOREM 2: Local lower bounds L(d) (local.json) ===")
    lcerts = json.loads((base / "local.json").read_text(encoding="utf-8"))["certs"]
    for i, cert in enumerate(lcerts, 1):
        res = verify_certificate(cert, i)
        assert res["ok"], f"local cert {i} failed: {res}"
        # Verify d^2 >= 2 R^2
        assert res["d"] * res["d"] >= 2 * res["R"] * res["R"], f"d < R*sqrt2 for {res['d']}"
        print(
            f"  d={float(res['d']):.4f} ({res['d']}): R={float(res['R']):.6f}, "
            f"L(d) >= {float(res['L_lo']):.8f}, L(d)/2 >= {float(res['L_half_lo']):.8f}"
        )

    # 4. Theorem 3: cfg-0.725-5.json
    print("\n=== THEOREM 3: Single-endpoint witness (cfg-0.725-5.json) ===")
    wres = check_witness_exact(base / "cfg-0.725-5.json", perturb=False)
    print(
        f"  N={wres['n']}, a={wres['a']} ({float(wres['a']):.6f}), pairs={wres['pairs_checked']}, "
        f"violations={wres['violations']}, min_pair={wres['min_pair']}, min_dist2/a2={wres['min_dist2_over_a2']}"
    )
    print(f"  min_pair coords: {wres['x_min_pair_0']} and {wres['x_min_pair_1']}")
    print(f"  E(x1) = {float(wres['E_0']):.12f}  (<= -1: {wres['E_0'] <= -1})")
    print(f"  E(x2) = {float(wres['E_1']):.12f}  (<= -1: {wres['E_1'] <= -1})")
    assert wres["violations"] == 0 and wres["min_dist2_over_a2"] == 1
    assert min(wres["E_0"], wres["E_1"]) <= -1

    # 5. Negative controls (independent)
    print("\n=== NEGATIVE CONTROLS ===")
    # (a) Last interval beta -> 0.7075
    bad_a = json.loads(json.dumps(certs[-1]))
    bad_a["beta"] = "7075/10000"
    ra = verify_certificate(bad_a)
    print(f"  (a) beta=0.7075 -> ok={ra['ok']} ({ra.get('reason', '')})")
    assert not ra["ok"]

    # (b) Halve max psi weight in last cert
    bad_b = json.loads(json.dumps(certs[-1]))
    mi = max(range(len(bad_b["psi"])), key=lambda k: bad_b["psi"][k])
    bad_b["psi"][mi] //= 2
    rb = verify_certificate(bad_b)
    print(f"  (b) halve max psi[{mi}] -> ok={rb['ok']} ({rb.get('reason', '')})")
    assert not rb["ok"]

    # (c) Tail constant c * 0.99 in last cert
    bad_c = json.loads(json.dumps(certs[-1]))
    bad_c["c"] = str(frac(bad_c["c"]) * Fraction(99, 100))
    rc = verify_certificate(bad_c)
    print(f"  (c) tail c*0.99 -> ok={rc['ok']} ({rc.get('reason', '')})")
    assert not rc["ok"]

    # (d) Perturb witness cfg-0.725-5.json closer
    wbad = check_witness_exact(base / "cfg-0.725-5.json", perturb=True)
    print(f"  (d) witness perturbed -> violations={wbad['violations']}, min_dist2/a2={float(wbad['min_dist2_over_a2']):.10f}")
    assert wbad["violations"] >= 1

    print(f"\nALL CHECKS & CONTROLS PASSED in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
