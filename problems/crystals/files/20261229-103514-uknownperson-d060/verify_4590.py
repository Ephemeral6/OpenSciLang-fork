"""Standalone independent verification script for crystals/20261226-100502-gavinnull-4590.

Usage:
    python verify_4590.py primal-d26.json dual-R5.json

Requires: mpmath (for rigorous interval arithmetic on F(k) and quadrature control).
Does NOT import crystal.py, verify_dual.py, or recheck.py.
"""
import json
import math
import sys
import time
from fractions import Fraction
import mpmath as mp


# ---------- Exact integer polynomial utilities (for primal certificate) ----------

def poly_add(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i, c in enumerate(a):
        res[i] += c
    for i, c in enumerate(b):
        res[i] += c
    return res


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                res[i + j] += ca * cb
    return res


def poly_shift(coeffs, B):
    """Return coefficients of P(x + B) via Horner/synthetic division."""
    p = list(coeffs)
    n = len(p)
    out = [0] * n
    for k in range(n):
        for i in range(n - 2, k - 1, -1):
            p[i] += B * p[i + 1]
        out[k] = p[k]
    return out


def poly_mobius_pos_test(coeffs, lo, hi):
    """Return True iff P((lo + hi*t)/(1+t)) * (1+t)^d has all coeffs >= 0 via O(d^2) Horner.

    Steps:
      1. Substitute x = lo + u  (Horner shift by lo)
      2. Scale u = (hi - lo)*v  (diagonal scaling)
      3. Substitute v = 1/(1+w) (reverse coeffs, then Horner shift by 1)
    Works with exact integer/Fraction arithmetic (cleared via LCM of denominators).
    """
    d = len(coeffs) - 1
    # Step 1: P(lo + u) via Horner in exact Fractions -> wait, use dyadic common denom
    width = hi - lo
    # Since lo, hi are dyadic (power-of-2 denom), shift in integer arithmetic!
    q = max(lo.denominator, width.denominator)
    a = lo.numerator * (q // lo.denominator)
    w = width.numerator * (q // width.denominator)
    # Q(s) = q^d * P(s / q) has coeffs coeffs[k] * q^(d-k)
    q_pow = 1
    p = [0] * (d + 1)
    for k in range(d, -1, -1):
        p[k] = coeffs[k] * q_pow
        q_pow *= q
    # Shift s = a + u'
    for k in range(d + 1):
        for i in range(d - 1, k - 1, -1):
            p[i] += a * p[i + 1]
    # Scale u' = w * v
    w_pow = 1
    for k in range(d + 1):
        p[k] *= w_pow
        w_pow *= w
    # Reverse to get v^d * R(1/v), then shift by 1 to get (1+t)^d * R(1/(1+t))
    p.reverse()
    for k in range(d + 1):
        for i in range(d - 1, k - 1, -1):
            p[i] += p[i + 1]
    return all(c >= 0 for c in p) and any(c > 0 for c in p)


def prove_poly_nonneg_pos_axis(coeffs, max_depth=40):
    """Prove P(x) > 0 on [0, inf) via tail shift + dyadic Mobius subdivision."""
    # Trim trailing zeros
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    assert coeffs[-1] > 0, "Leading coeff must be positive"
    assert coeffs[0] > 0, "Constant term must be positive"
    # Find power-of-2 tail B such that P(B + t) has all coeffs >= 0
    B = 1
    while B <= 1 << 20:
        shifted = poly_shift(coeffs, B)
        if all(c >= 0 for c in shifted):
            break
        B *= 2
    else:
        return False, 0, None
    # Subdivide [0, B] with Mobius positivity test
    stack = [(Fraction(0), Fraction(B), 0)]
    pieces = 0
    while stack:
        lo, hi, depth = stack.pop()
        if poly_mobius_pos_test(coeffs, lo, hi):
            pieces += 1
        else:
            if depth >= max_depth:
                return False, pieces, B
            mid = (lo + hi) / 2
            stack.append((mid, hi, depth + 1))
            stack.append((lo, mid, depth + 1))
    return True, pieces, B


def build_h_poly(p_fracs):
    """Exact polynomial N(y) with y=r^2 such that h(r) = N(r^2) / (1+r^2)^M.

    For W(k) = e^-k k^2 sum_{n=0}^d p_n k^n:
      H(r) = (1/r) int_0^inf k^{n+3} e^-k sin(rk) dk
           = (n+3)! / (1+r^2)^{n+4} * Im[(1+ir)^{n+4}] / r.
    Using binomial expansion:
      Im[(1+ir)^m] / r = sum_{j odd, 1<=j<=m} C(m,j) (-1)^((j-1)/2) y^((j-1)/2).
    """
    d = len(p_fracs) - 1
    M = d + 4
    den = math.lcm(*(c.denominator for c in p_fracs))
    p_int = [c.numerator * (den // c.denominator) for c in p_fracs]
    # Precompute powers of (1+y)
    p1y = [[1]]
    for _ in range(d + 1):
        p1y.append(poly_mul(p1y[-1], [1, 1]))
    # Accumulate den * (1+y)^M * H(r)
    num = [0]
    for n, pn in enumerate(p_int):
        if pn == 0:
            continue
        m = n + 4
        fac = math.factorial(m - 1)
        im_poly = []
        for j in range(1, m + 1, 2):
            sign = 1 if ((j - 1) // 2) % 2 == 0 else -1
            im_poly.append(sign * math.comb(m, j))
        term = poly_mul(im_poly, p1y[M - m])
        term = [pn * fac * c for c in term]
        num = poly_add(num, term)
    return num, den, M


def check_primal(primal_path, scale=Fraction(1)):
    with open(primal_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    s = Fraction(data["s"])
    p_fracs = [Fraction(x) * scale for x in data["p"]]
    d = len(p_fracs) - 1
    # Condition (A): p(k) >= 0 on [0, inf)
    den_p = math.lcm(*(c.denominator for c in p_fracs))
    p_int = [c.numerator * (den_p // c.denominator) for c in p_fracs]
    ok_a, pcs_a, B_a = prove_poly_nonneg_pos_axis(list(p_int))

    # Condition (B): V(s*r) - H(r) >= 0 on (0, inf)
    # V(s*r) = (s*r)^-12 - 2*(s*r)^-6 = (1 - 2 s^6 y^3) / (s^12 y^6)
    # Multiply by den_h * s_num^12 * y^6 * (1+y)^M
    num_h, den_h, M = build_h_poly(p_fracs)
    sn, sd = s.numerator, s.denominator
    # (1 - 2 s^6 y^3) * sd^12 * s_num^0 -> sd^12 - 2 * sd^6 * sn^6 * y^3
    v_poly = [0] * 4
    v_poly[0] = sd ** 12
    v_poly[3] = -2 * (sd ** 6) * (sn ** 6)
    p1y_M = [1]
    for _ in range(M):
        p1y_M = poly_mul(p1y_M, [1, 1])
    t1 = [den_h * c for c in poly_mul(v_poly, p1y_M)]
    t2 = [0] * 6 + [-(sn ** 12) * c for c in num_h]
    G = poly_add(t1, t2)
    ok_b, pcs_b, B_b = prove_poly_nonneg_pos_axis(list(G))

    h0 = Fraction(num_h[0], den_h)
    lb = -h0 / 2
    return {
        "deg": d, "s": s, "ok_a": ok_a, "pcs_a": pcs_a, "B_a": B_a,
        "ok_b": ok_b, "pcs_b": pcs_b, "B_b": B_b, "deg_b": len(G) - 1,
        "lb_frac": lb, "lb_float_down": mp_round_down_12(lb), "p_fracs": p_fracs,
        "num_h": num_h, "den_h": den_h, "M": M,
    }


def mp_round_down_12(fr):
    with mp.workdps(60):
        val = mp.mpf(fr.numerator) / mp.mpf(fr.denominator)
        scaled = mp.floor(val * mp.mpf(10 ** 12))
        return f"{mp.nstr(scaled / mp.mpf(10 ** 12), 14)}"


def mp_round_up_12(fr):
    with mp.workdps(60):
        val = mp.mpf(fr.numerator) / mp.mpf(fr.denominator)
        scaled = mp.ceil(val * mp.mpf(10 ** 12))
        return f"{mp.nstr(scaled / mp.mpf(10 ** 12), 14)}"


def mp_round_down_12_mpf(val):
    with mp.workdps(60):
        scaled = mp.floor(val * mp.mpf(10 ** 12))
        return f"{mp.nstr(scaled / mp.mpf(10 ** 12), 14)}"


# ---------- Dual proof using sharp k-dependent curvature bound ----------

def dual_load(dual_path, w_scale=Fraction(1)):
    with open(dual_path, "r", encoding="utf-8") as f:
        d = json.load(f)
    R = Fraction(d["R"])
    tau = Fraction(d["tau"])
    shells = [(Fraction(r), Fraction(w) * w_scale) for r, w in d["shells"]]
    return R, tau, shells


def dual_exact_stats(R, tau, shells):
    sum_w = sum(w for _, w in shells)
    F0 = 1 + sum_w - tau * (R ** 3) / 3
    S_wr = sum(w / r for r, w in shells)
    M2_glob = sum(w * r * r / 3 for r, w in shells) + tau * (R ** 5) / 15
    A6 = sum(w * (r ** -6) for r, w in shells) + tau * (R ** -3) / 3
    A12 = sum(w * (r ** -12) for r, w in shells) + tau * (R ** -9) / 9
    return F0, S_wr, M2_glob, A6, A12


def F_and_Fp_iv(k_iv, R_iv, tau_iv, shells_iv):
    """Interval enclosures of F(k) and F'(k) using mpmath.iv."""
    iv = mp.iv
    s = iv.mpf(1)
    sp = iv.mpf(0)
    for r, w in shells_iv:
        x = k_iv * r
        sx = iv.sin(x)
        cx = iv.cos(x)
        s += w * (sx / x)
        sp += w * r * ((x * cx - sx) / (x * x))
    xR = k_iv * R_iv
    sR = iv.sin(xR)
    cR = iv.cos(xR)
    xR2 = xR * xR
    xR3 = xR2 * xR
    xR4 = xR2 * xR2
    s -= tau_iv * (sR - xR * cR) / (k_iv * k_iv * k_iv)
    sp -= tau_iv * R_iv * (R_iv ** 3) * (((xR2 - 3) * sR + 3 * xR * cR) / xR4)
    return s, sp


def F_val_mpf(k, R, tau, shells):
    s = mp.mpf(1)
    if k == 0:
        return 1 + sum(w for _, w in shells) - tau * (R ** 3) / 3
    for r, w in shells:
        x = k * r
        s += w * mp.sin(x) / x
    xR = k * R
    s -= tau * (mp.sin(xR) - xR * mp.cos(xR)) / (k ** 3)
    return s


def M2_bound_on_interval(a, b, R_f, tau_f, shells_f, M2_glob_f):
    """Rigorous upper bound on |F''(k)| for k in [a, b] (rounded UP safely).

    g1(x) = sin(x)/x => |g1''(x)| <= min(1/3, 1/x + 2/x^2 + 2/x^3).
    g2(x) = (sin x - x cos x)/x^3 => |g2''(x)| <= min(1/15, 1/x^2 + 5/x^3 + 12/x^4 + 12/x^5).
    Since g2(kR) = (sin(kR)-kR cos(kR))/(k^3 R^3), multiplying by R^3 gives the kernel
    in F, whose second k-derivative multiplies by R^5.
    """
    if a <= 0:
        return M2_glob_f
    tot = 0.0
    for r, w in shells_f:
        x = a * r
        b1 = min(1.0 / 3.0, 1.0 / x + 2.0 / (x * x) + 2.0 / (x * x * x))
        tot += w * r * r * b1
    xR = a * R_f
    b2 = min(1.0 / 15.0, 1.0 / (xR * xR) + 5.0 / (xR ** 3) + 12.0 / (xR ** 4) + 12.0 / (xR ** 5))
    tot += tau_f * (R_f ** 5) * b2
    return min(M2_glob_f, tot * 1.001)  # +0.1% safety factor over IEEE754 rounding


def F_iv(k_iv, R_iv, tau_iv, shells_iv):
    """Interval enclosure of F(k) using mpmath.iv."""
    iv = mp.iv
    s = iv.mpf(1)
    for r, w in shells_iv:
        x = k_iv * r
        s += w * (iv.sin(x) / x)
    xR = k_iv * R_iv
    s -= tau_iv * (iv.sin(xR) - xR * iv.cos(xR)) / (k_iv * k_iv * k_iv)
    return s


def prove_dual_ge(R, tau, shells, target_frac, k_tail=Fraction(256), dps=40, max_evals=50000):
    F0, S_wr, M2_glob, _, _ = dual_exact_stats(R, tau, shells)
    # 1. Exact tail check for k >= k_tail: 1 - S_wr/k - tau*(1+kR)/k^3 > target
    tail_lb = 1 - S_wr / k_tail - tau * (1 + k_tail * R) / (k_tail ** 3)
    if tail_lb <= target_frac:
        return False, "tail_fail", 0, None

    # 2. Near-zero check on [0, k0] with F(k) >= F0 - M2_glob * k^2 / 2
    k0 = Fraction(1, 256)
    if (F0 - M2_glob * k0 * k0 / 2) <= target_frac:
        return False, "near0_fail", 0, None

    # 3. Secant + k-dependent curvature branch-and-bound in mpmath.iv on [k0, k_tail]
    #    For any C^2 function on [a, b]: F(k) >= min(F(a), F(b)) - max|F''| * (b-a)^2 / 8.
    R_f = float(R)
    tau_f = float(tau)
    shells_f = [(float(r), float(w)) for r, w in shells]
    M2_glob_f = float(M2_glob)

    with mp.workdps(dps):
        iv = mp.iv
        R_iv = iv.mpf(R.numerator) / iv.mpf(R.denominator)
        tau_iv = iv.mpf(tau.numerator) / iv.mpf(tau.denominator)
        shells_iv = [(iv.mpf(r.numerator) / iv.mpf(r.denominator),
                      iv.mpf(w.numerator) / iv.mpf(w.denominator)) for r, w in shells]
        tgt_iv = iv.mpf(target_frac.numerator) / iv.mpf(target_frac.denominator)

        evals = 0
        cache = {}

        def eval_pt(k_fr):
            nonlocal evals
            if k_fr not in cache:
                k_iv = iv.mpf(k_fr.numerator) / iv.mpf(k_fr.denominator)
                cache[k_fr] = F_iv(k_iv, R_iv, tau_iv, shells_iv)
                evals += 1
            return cache[k_fr]

        # Seed with unit-width subintervals on [k0, k_tail] (dyadic boundaries)
        bounds = [k0] + [Fraction(j) for j in range(1, int(k_tail) + 1)]
        stack = [(bounds[i], bounds[i + 1], 0) for i in range(len(bounds) - 2, -1, -1)]
        max_depth = 0
        while stack:
            a, b, depth = stack.pop()
            if depth > max_depth:
                max_depth = depth
            fa = eval_pt(a)
            fb = eval_pt(b)
            if fa.b < tgt_iv.a:
                return False, f"refuted at k={float(a):.7f} (F_hi={mp.nstr(fa.b, 8)} < target)", evals, a
            if fb.b < tgt_iv.a:
                return False, f"refuted at k={float(b):.7f} (F_hi={mp.nstr(fb.b, 8)} < target)", evals, b
            w = b - a
            m2_val = M2_bound_on_interval(float(a), float(b), R_f, tau_f, shells_f, M2_glob_f)
            err = iv.mpf(m2_val) * (iv.mpf(w.numerator) / iv.mpf(w.denominator)) ** 2 / 8
            if min(fa.a, fb.a) - err.b > tgt_iv.b:
                continue
            if evals >= max_evals or depth >= 45:
                return False, f"inconclusive at [{float(a):.7f}, {float(b):.7f}]", evals, (a + b) / 2
            m = (a + b) / 2
            stack.append((m, b, depth + 1))
            stack.append((a, m, depth + 1))
    return True, f"PROVED (evals={evals}, max_depth={max_depth})", evals, None


def main():
    t0 = time.time()
    primal_path = sys.argv[1]
    dual_path = sys.argv[2]

    # 1. Primal exact check + positive integral control
    res_p = check_primal(primal_path)
    print(f"=== PRIMAL CERTIFICATE (deg={res_p['deg']}, s={res_p['s']}) ===")
    print(f"  (A) p(k) > 0 on [0,inf):    {res_p['ok_a']} ({res_p['pcs_a']} pieces + tail from {res_p['B_a']})")
    print(f"  (B) V(sr)-h(r) > 0:         {res_p['ok_b']} (deg {res_p['deg_b']}, {res_p['pcs_b']} pieces + tail from {res_p['B_b']})")
    print(f"  Lower bound -h(0)/2 (down): {res_p['lb_float_down']}")

    # Quadrature positive control on h(r) at r=0.7 and r=2.3
    with mp.workdps(50):
        p_mp = [mp.mpf(c.numerator) / mp.mpf(c.denominator) for c in res_p["p_fracs"]]
        def h_closed(r):
            y = r * r
            num = mp.mpf(0)
            for c in reversed(res_p["num_h"]):
                num = num * y + c
            return num / (mp.mpf(res_p["den_h"]) * ((1 + y) ** res_p["M"]))
        def h_quad(r):
            def f(k):
                pk = mp.mpf(0)
                for c in reversed(p_mp):
                    pk = pk * k + c
                return k * mp.sin(r * k) * mp.exp(-k) * k * k * pk / r
            return mp.quad(f, [0, 5, 15, 40, mp.inf])
        for rv in (mp.mpf("0.7"), mp.mpf("2.3")):
            hc = h_closed(rv)
            hq = h_quad(rv)
            print(f"  Control h({rv}): closed={mp.nstr(hc, 15)}, quad={mp.nstr(hq, 15)}, diff={mp.nstr(abs(hc-hq), 3)}")

    # 2. Dual exact stats & derivative bound sanity control
    R, tau, shells = dual_load(dual_path)
    F0, S_wr, M2_glob, A6, A12 = dual_exact_stats(R, tau, shells)
    E_orig = A12 / 2 - A6
    print(f"\n=== DUAL EXACT QUANTITIES (R={R}, {len(shells)} shells) ===")
    print(f"  F(0) = {float(F0):.12f}  sum w/r = {float(S_wr):.6f}  M2_glob = {float(M2_glob):.6f}")
    print(f"  A6 = {mp_round_down_12(A6)}  A12 = {mp_round_down_12(A12)}")
    print(f"  E(lam=1, c=1) = {mp_round_down_12(E_orig)}")

    # Sanity control on analytic M2_bound_on_interval vs actual |F''(k)| at several k
    with mp.workdps(50):
        R_m = mp.mpf(R.numerator) / mp.mpf(R.denominator)
        tau_m = mp.mpf(tau.numerator) / mp.mpf(tau.denominator)
        sh_m = [(mp.mpf(r.numerator) / mp.mpf(r.denominator), mp.mpf(w.numerator) / mp.mpf(w.denominator)) for r, w in shells]
        R_f, tau_f, sh_f = float(R), float(tau), [(float(r), float(w)) for r, w in shells]
        for kv in (0.5, 5.0, 20.0, 60.1, 200.0):
            fpp = abs(mp.diff(lambda k: F_val_mpf(k, R_m, tau_m, sh_m), mp.mpf(kv), 2))
            bnd = M2_bound_on_interval(kv, kv + 0.01, R_f, tau_f, sh_f, float(M2_glob))
            assert float(fpp) <= bnd, f"Bound violated at k={kv}: {fpp} > {bnd}"
        print("  Control M2_bound(a,b) >= |F''(k)| at k=0.5,5,20,60.1,200: PASS")

    # High-precision floating minimum of F
    with mp.workdps(60):
        R_m = mp.mpf(R.numerator) / mp.mpf(R.denominator)
        tau_m = mp.mpf(tau.numerator) / mp.mpf(tau.denominator)
        sh_m = [(mp.mpf(r.numerator) / mp.mpf(r.denominator), mp.mpf(w.numerator) / mp.mpf(w.denominator)) for r, w in shells]
        k_star = mp.findroot(lambda k: mp.diff(lambda x: F_val_mpf(x, R_m, tau_m, sh_m), k, 1), mp.mpf("60.09656"))
        f_star = F_val_mpf(k_star, R_m, tau_m, sh_m)
        lam_star = 1 / (1 - f_star)
        print(f"  Floating min F: k*={mp.nstr(k_star, 16)}, F(k*)={mp.nstr(f_star, 16)}, lam*={mp.nstr(lam_star, 16)}")

    # 3. Rigorous dual proof at lam = 1.00326016176
    lam_ok = Fraction("1.00326016176")
    tgt_ok = 1 - 1 / lam_ok
    ok_d, msg_d, _, _ = prove_dual_ge(R, tau, shells, tgt_ok)
    E_new = -lam_ok * A6 * A6 / (2 * A12)
    E_lam_only = lam_ok * (A12 / 2 - A6)
    c6 = A12 / A6
    E_c_only = (A12 / (c6 * c6) - 2 * A6 / c6) / 2
    print(f"\n=== RIGOROUS DUAL PROOF (lam={lam_ok}) ===")
    print(f"  Status: {msg_d}")
    print(f"  target 1-1/lam = {float(tgt_ok):.16f}")
    print(f"  Upper bound -lam*A6^2/(2*A12) (rounded up): {mp_round_up_12(E_new)}")
    print(f"  Decomp: lam-only={float(E_lam_only):.6f}, c-only={float(E_c_only):.6f}, both={float(E_new):.6f}")

    # 4. Three negative controls
    print("\n=== NEGATIVE CONTROLS ===")
    res_bad_p = check_primal(primal_path, scale=Fraction(999, 1000))
    print(f"  (a) p*0.999: ok_a={res_bad_p['ok_a']}, ok_b={res_bad_p['ok_b']} (expected ok_b=False)")
    lam_bad = Fraction("1.00326016177")
    ok_bad_l, msg_bad_l, _, _ = prove_dual_ge(R, tau, shells, 1 - 1 / lam_bad)
    print(f"  (b) lam={lam_bad}: ok={ok_bad_l}, {msg_bad_l}")
    R_b, tau_b, sh_b = dual_load(dual_path, w_scale=Fraction(101, 100))
    ok_bad_w, msg_bad_w, _, _ = prove_dual_ge(R_b, tau_b, sh_b, Fraction(0))
    print(f"  (c) w*1.01, target=0: ok={ok_bad_w}, {msg_bad_w}")

    print(f"\nElapsed: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
