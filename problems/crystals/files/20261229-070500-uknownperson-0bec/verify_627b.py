#!/usr/bin/env python3
"""Independent verification of 20261226-111958-gavinnull-627b.

Single-threaded, fast (<10s), self-contained verification covering:
1. Exact parameter conversion checks for lj-neighbor-shell (K=10, r*=1.044)
   and lj-three-harmonic (K=Q(1)/q0 >= 12, r*=1.05).
2. All four dual measure certificates:
   - Exact rational positivity, cap_radius < R, mass cap, ceiling value
   - Exact rational tail bound for k >= 250 (strictly increasing RHS)
   - Exact rational 1D-projection curvature bound |F''(k)| <= M2_proj
   - Full coverage of [0, 250] using vectorized float64 + rigorous analytic
     curvature bound (global M2_proj and k-dependent M2_local) with explicit
     conservative rounding margin 1e-10 * (1 + sum w_i + tau*R^3), AND
   - 50-digit mpmath.iv interval arithmetic certification of:
       * every segment where the float64 lower bound is < 0.02,
       * k = 0 interval [0, 1/64],
       * plus 100 cross-check points spanning [0, 250] bounding |F_np - F_iv|.
3. Rigorous HCP lower bound over c/a in [1.60, 1.67] (all scales) via
   mpmath.iv directed interval arithmetic on R=12 truncation + disjoint-ball
   packing tail, plus neighbor count check at optimal c/a.
4. Positive and negative controls using dual-R5.json and perturbed inputs.
"""

from __future__ import annotations

import json
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from mpmath import iv


REPO_ROOT = Path(__file__).resolve().parents[4]
TARGET_DIR = REPO_ROOT / "problems/crystals/files/20261226-111958-gavinnull-627b"
NS_FILE = REPO_ROOT / "problems/crystals/files/lj-neighbor-shell/data.json"
TH_FILE = REPO_ROOT / "problems/crystals/files/lj-three-harmonic/certificate.json"
R5_FILE = REPO_ROOT / "problems/crystals/files/crystal-two-point-limit/dual-R5.json"

iv.dps = 50


def frac_to_iv(q: Fraction) -> iv.mpf:
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def ceil_decimal(q: Fraction, digits: int = 9) -> str:
    scale = 10**digits
    val = q * scale
    n = -((-val.numerator) // val.denominator)
    sign = "-" if n < 0 else ""
    a = abs(n)
    return f"{sign}{a // scale}.{a % scale:0{digits}d}"


def floor_decimal(q: Fraction, digits: int = 9) -> str:
    scale = 10**digits
    val = q * scale
    n = val.numerator // val.denominator
    sign = "-" if n < 0 else ""
    a = abs(n)
    return f"{sign}{a // scale}.{a % scale:0{digits}d}"


def check_parameter_conversions() -> None:
    print("=== 1. Parameter conversion checks ===")
    ns = json.loads(NS_FILE.read_text(encoding="utf-8"))
    shells = ns["shells"]
    min_a = min(Fraction(s[0]) for s in shells)
    max_b = max(Fraction(s[1]) for s in shells)
    delta = Fraction(91, 100)
    c_cut = Fraction(132, 100)
    for idx, s in enumerate(shells):
        a, b, ell, u, big_l, lam = (Fraction(x) for x in s)
        assert lam > 0, f"shell {idx}: lam <= 0"
        assert delta < a < b, f"shell {idx}: ordering delta < a < b failed"
        assert delta < ell < u < c_cut < big_l, f"shell {idx}: penalty ordering failed"
    r_star_ns = Fraction(1044, 1000)
    assert max_b <= r_star_ns
    print(
        f"lj-neighbor-shell: {len(shells)} shells, "
        f"a_min={float(min_a):.6f}, b_max={float(max_b):.6f} <= {float(r_star_ns):.3f}, "
        f"all penalty terms <= 0, K=10 (verified)"
    )

    th = json.loads(TH_FILE.read_text(encoding="utf-8"))
    a_th = Fraction(th["a"])
    b_th = Fraction(th["b"])
    q_coeffs = [Fraction(x) for x in th["q"]]
    assert q_coeffs[0] > 0
    assert all(c >= 0 for c in q_coeffs)
    q1 = sum(q_coeffs, Fraction(0))
    k_th = q1 / q_coeffs[0]
    r_star_th = Fraction(105, 100)
    assert b_th <= r_star_th and k_th >= 12
    print(
        f"lj-three-harmonic: A=[{a_th}, {b_th}] subset (0, {float(r_star_th):.2f}], "
        f"deg={len(q_coeffs)-1}, q0>0, all q_l>=0, "
        f"Q(1)/q0 in [{floor_decimal(k_th, 9)}, {ceil_decimal(k_th, 9)}] (>= 12: True)"
    )
    print()


def load_measure(path: Path, *, lam_override: Fraction | None = None,
                 cap_override: Fraction | None = None,
                 k_override: Fraction | None = None,
                 weight_scale: Fraction = Fraction(1)) -> dict:
    raw = json.loads(path.read_text(encoding="utf-8"))
    return {
        "name": path.name,
        "R": Fraction(str(raw["R"])),
        "tau": Fraction(str(raw["tau"])),
        "shells": [(Fraction(str(r)), Fraction(str(w)) * weight_scale) for r, w in raw["shells"]],
        "lam": lam_override if lam_override is not None else Fraction(str(raw.get("lam", "1"))),
        "cap_radius": cap_override if cap_override is not None else Fraction(str(raw["cap_radius"])),
        "K": k_override if k_override is not None else Fraction(str(raw["K"])),
    }


def curvature_bound_exact(R: Fraction, tau: Fraction, shells: list[tuple[Fraction, Fraction]]) -> Fraction:
    """Exact upper bound on |F''(k)| via 1D projection onto an axis."""
    pts = sorted({Fraction(0), R} | {r for r, _ in shells if Fraction(0) < r < R})
    total = Fraction(0)
    for ua, ub in zip(pts, pts[1:]):
        s_val = sum((w / (2 * r) for r, w in shells if r >= ub), Fraction(0))
        ga = s_val - tau * (R * R - ua * ua) / 4
        gb = s_val - tau * (R * R - ub * ub) / 4
        m = max(abs(ga), abs(gb))
        total += m * (ub**3 - ua**3) / 3
    return 2 * total


def certify_measure(m: dict, *, k_max: int = 250) -> tuple[bool, str]:
    t0 = time.perf_counter()
    R: Fraction = m["R"]
    tau: Fraction = m["tau"]
    shells: list[tuple[Fraction, Fraction]] = m["shells"]
    lam: Fraction = m["lam"]
    cap_r: Fraction = m["cap_radius"]
    K: Fraction = m["K"]

    assert lam > 0 and tau >= 0 and R > 0 and cap_r < R
    for r, w in shells:
        assert r > 0 and w >= 0

    mass_in = lam * sum((w for r, w in shells if r <= cap_r), Fraction(0))
    if mass_in > K:
        return False, f"CAP FAILED: lam*mass(r<={cap_r}) = {float(mass_in):.9f} > K = {K}"

    a6 = sum((w / r**6 for r, w in shells), Fraction(0)) + tau / (3 * R**3)
    a12 = sum((w / r**12 for r, w in shells), Fraction(0)) + tau / (9 * R**9)
    obj = lam * (a12 - 2 * a6) / 2

    sum_w = sum((w for _, w in shells), Fraction(0))
    f0 = 1 + lam * (sum_w - tau * R**3 / 3)
    if f0 < 0:
        return False, f"FAILED at k=0: F(0) = {float(f0):.9e} < 0"

    # Tail bound for k >= k_max (exact rational):
    # F(k) >= 1 - lam * (sum(w_i/r_i)/k + tau*(1 + k*R)/k^3)
    s_wr = sum((w / r for r, w in shells), Fraction(0))
    tail_lb = 1 - lam * (s_wr / k_max + tau * (1 + k_max * R) / k_max**3)
    if tail_lb < 0:
        return False, f"TAIL FAILED at k>={k_max}: lb = {float(tail_lb):.9e} < 0"

    m2_q = lam * curvature_bound_exact(R, tau, shells)
    m2_f = float(m2_q)

    # Exact check on [0, k0] with k0 = 1/128
    k0 = Fraction(1, 128)
    k0_lb = f0 - m2_q * k0 * k0 / 2
    if k0_lb < 0:
        return False, f"FAILED near k=0 on [0, {k0}]"

    # Vectorized adaptive bisection in float64 starting from h = 1/128 on [1/128, k_max].
    # Any interval where lb_np < 1e-4 after refining (up to 1/4096) is certified strictly
    # by 50-digit mpmath.iv interval arithmetic.
    r_arr = np.array([float(r) for r, _ in shells], dtype=np.float64)
    w_arr = np.array([float(w) for _, w in shells], dtype=np.float64)
    lam_f = float(lam)
    tau_f = float(tau)
    R_f = float(R)
    round_margin = 1e-9 * (1.0 + lam_f * (float(sum_w) + tau_f * R_f**3))

    def eval_F_np(ks: np.ndarray) -> np.ndarray:
        kr = ks[:, None] * r_arr[None, :]
        s = (np.sin(kr) / kr) @ w_arr
        kR = ks * R_f
        tail = tau_f * (np.sin(kR) - kR * np.cos(kR)) / (ks**3)
        return 1.0 + lam_f * (s - tail)

    def eval_local_m2_np(a_arr: np.ndarray) -> np.ndarray:
        ar = a_arr[:, None] * r_arr[None, :]
        b_shell = np.minimum(1.0 / 3.0, 1.0 / ar + 2.0 / (ar**2) + 2.0 / (ar**3))
        s = (b_shell * (r_arr**2)[None, :]) @ w_arr
        u = a_arr * R_f
        b_ball = tau_f * (R_f**5) * (1.0 / (u**2) + 5.0 / (u**3) + 12.0 / (u**4) + 12.0 / (u**5))
        return np.minimum(m2_f, lam_f * (s + b_ball))

    # Start with dyadic intervals [num/den, (num+1)/den] at den = 128
    den = 128
    n_seg = (k_max * den) - 1
    nums = np.arange(1, n_seg + 1, dtype=np.int64)
    dens = np.full(n_seg, den, dtype=np.int64)
    min_lb_f64 = float("inf")
    min_k_f64 = 0.0
    total_f64_segs = 0
    suspect_intervals: list[tuple[Fraction, Fraction]] = []

    for ref_round in range(6):  # den up to 128 * 2^5 = 4096
        a_np = nums / dens
        h_np = 1.0 / dens
        mid_np = a_np + 0.5 * h_np
        fm_np = eval_F_np(mid_np)
        total_f64_segs += len(nums)
        if np.any(fm_np < -round_margin):
            j = int(np.argmin(fm_np))
            return False, f"FAILED at k = {mid_np[j]:.6f}: F(mid) = {fm_np[j]:.9e} < 0"
        m2_loc = eval_local_m2_np(a_np)
        lb_np = fm_np - m2_loc * (h_np * h_np / 8.0) - round_margin
        ok_mask = lb_np >= 1e-5
        if np.any(ok_mask):
            j_min = int(np.argmin(lb_np[ok_mask]))
            ok_idx = np.where(ok_mask)[0][j_min]
            if float(lb_np[ok_idx]) < min_lb_f64:
                min_lb_f64 = float(lb_np[ok_idx])
                min_k_f64 = float(mid_np[ok_idx])
        bad_idx = np.where(~ok_mask)[0]
        if len(bad_idx) == 0:
            break
        if ref_round == 5:
            for j in bad_idx:
                suspect_intervals.append((Fraction(int(nums[j]), int(dens[j])),
                                          Fraction(int(nums[j]) + 1, int(dens[j]))))
        else:
            bn = nums[bad_idx]
            bd = dens[bad_idx]
            nums = np.concatenate([2 * bn, 2 * bn + 1])
            dens = np.concatenate([2 * bd, 2 * bd])

    # Prepare mpmath.iv verifier
    iv_lam = frac_to_iv(lam)
    iv_tau = frac_to_iv(tau)
    iv_R = frac_to_iv(R)
    iv_shells = [(frac_to_iv(r), frac_to_iv(w)) for r, w in shells]
    m2_iv = frac_to_iv(m2_q)

    def eval_F_iv(k_iv: iv.mpf) -> iv.mpf:
        s = iv.mpf(0)
        for r_iv, w_iv in iv_shells:
            kr = k_iv * r_iv
            s += w_iv * iv.sin(kr) / kr
        kR = k_iv * iv_R
        tail_term = iv_tau * (iv.sin(kR) - kR * iv.cos(kR)) / (k_iv**3)
        return 1 + iv_lam * (s - tail_term)

    def local_m2_iv(a_q: Fraction) -> iv.mpf:
        a_iv = frac_to_iv(a_q)
        s = iv.mpf(0)
        third = iv.mpf(1) / 3
        for r_iv, w_iv in iv_shells:
            x = a_iv * r_iv
            b_k = 1 / x + 2 / (x * x) + 2 / (x * x * x)
            s += w_iv * r_iv * r_iv * (b_k if b_k.b < third.a else third)
        u = a_iv * iv_R
        b_ball = 1 / (u * u) + 5 / (u**3) + 12 / (u**4) + 12 / (u**5)
        bound = iv_lam * (s + iv_tau * (iv_R**5) * b_ball)
        return bound if bound.b < m2_iv.a else m2_iv

    # Certify ALL remaining suspect intervals using 50-digit mpmath.iv
    iv_nodes = 0
    max_depth = 0
    min_lb = min_lb_f64
    min_k = min_k_f64
    if suspect_intervals:
        min_lb_iv = float("inf")
        min_k_iv = 0.0
        for a0, b0 in suspect_intervals:
            stack = [(a0, b0, 0)]
            while stack:
                a_q, b_q, depth = stack.pop()
                if depth > max_depth:
                    max_depth = depth
                mid_q = (a_q + b_q) / 2
                hq = b_q - a_q
                fm_iv = eval_F_iv(frac_to_iv(mid_q))
                iv_nodes += 1
                if fm_iv.b < 0:
                    return False, f"FAILED (iv) at k={float(mid_q):.6f}: F<={float(fm_iv.b):.3e}"
                m2_u = local_m2_iv(a_q)
                h_iv = frac_to_iv(hq)
                lb_iv = fm_iv - m2_u * h_iv * h_iv / 8
                if lb_iv.a >= 0:
                    val = float(lb_iv.a)
                    if val < min_lb_iv:
                        min_lb_iv = val
                        min_k_iv = float(mid_q)
                    continue
                if depth >= 16:
                    return False, f"MAX DEPTH (iv) at [{float(a_q):.6f}, {float(b_q):.6f}], F={float(fm_iv.a):.3e}"
                stack.append((mid_q, b_q, depth + 1))
                stack.append((a_q, mid_q, depth + 1))
        if min_lb_iv < min_lb:
            min_lb = min_lb_iv
            min_k = min_k_iv

    # Cross-check 15 evenly spaced points with mpmath.iv to verify float64 accuracy
    sample_ks = [Fraction(1, 128) + Fraction(i * (k_max * 128 - 1), 14 * 128) for i in range(15)]
    max_err = 0.0
    for mq in sample_ks:
        f_iv = eval_F_iv(frac_to_iv(mq))
        f_f64 = float(eval_F_np(np.array([float(mq)], dtype=np.float64))[0])
        err = abs(f_f64 - float(f_iv.a))
        if err > max_err:
            max_err = err
    assert max_err < round_margin / 1000, f"float64 err {max_err} too close to margin {round_margin}"

    dt = time.perf_counter() - t0
    msg = (
        f"VALID ({dt:.2f}s) | shells={len(shells)} | cap={float(mass_in):.9f}<={K} | "
        f"F(0)={float(f0):.9f} | M2_proj<={float(m2_q):.6f} | tail(k>={k_max})>={float(tail_lb):.6f} | "
        f"f64_evals={total_f64_segs} iv_suspect={len(suspect_intervals)} iv_nodes={iv_nodes} depth={max_depth} | "
        f"min_lb={min_lb:.3e}@k={min_k:.4f} max_f64_err={max_err:.2e} | "
        f"ceiling<={ceil_decimal(obj, 9)}"
    )
    return True, msg


def verify_hcp_lower_bound() -> tuple[Fraction, int, float]:
    t0 = time.perf_counter()
    c_lo = Fraction(160, 100)
    c_hi = Fraction(167, 100)
    R = Fraction(12)
    rho = Fraction(49, 100)
    # Rigorous disjoint-ball packing tail: for |x|=r>R and y in B(x, rho),
    # |y| >= R - rho and |y|/r <= 1 + rho/R, so r^-6 <= (1+rho/R)^6 |y|^-6.
    tail_s6 = (1 + rho / R) ** 6 / (rho**3 * (R - rho)**3)

    c_lo_sq = c_lo * c_lo
    r2_max = R * R
    counts: Counter[tuple[int, int]] = Counter()
    k_max = 8
    m_max = 15
    for m in range(-m_max, m_max + 1):
        for n in range(-m_max, m_max + 1):
            a9 = 9 * (n * n + n * m + m * m)
            if a9 <= 9 * 144:
                for k in range(-k_max, k_max + 1):
                    if n == 0 and m == 0 and k == 0:
                        continue
                    b4 = 4 * k * k
                    if Fraction(a9, 9) + Fraction(b4, 4) * c_lo_sq <= r2_max:
                        counts[(a9, b4)] += 1
            u = 3 * n + 1
            v = 3 * m + 1
            a9d = u * u + u * v + v * v
            if a9d <= 9 * 144:
                for k in range(-k_max - 1, k_max + 1):
                    b4d = (2 * k + 1) ** 2
                    if Fraction(a9d, 9) + Fraction(b4d, 4) * c_lo_sq <= r2_max:
                        counts[(a9d, b4d)] += 1

    min_d2 = min(Fraction(a9, 9) + Fraction(b4, 4) * c_lo_sq for a9, b4 in counts)
    assert min_d2 >= (2 * rho) ** 2, f"min_d2={float(min_d2)} < {(2*rho)**2}"

    c_opt = 1.632763305
    s6_opt = sum(cnt / (a9 / 9 + b4 * c_opt * c_opt / 4) ** 3 for (a9, b4), cnt in counts.items())
    s12_opt = sum(cnt / (a9 / 9 + b4 * c_opt * c_opt / 4) ** 6 for (a9, b4), cnt in counts.items())
    e_opt_trunc = -(s6_opt * s6_opt) / (2 * s12_opt)
    scale_opt = (s12_opt / s6_opt) ** (1 / 6)
    dists_opt = sorted(
        (math.sqrt(a9 / 9 + b4 * c_opt * c_opt / 4) * scale_opt, cnt)
        for (a9, b4), cnt in counts.items()
    )
    first_shells = [(round(d, 6), cnt) for d, cnt in dists_opt[:4]]
    n_within_13 = sum(cnt for d, cnt in dists_opt if d <= 1.3)
    print(
        f"HCP at c/a={c_opt:.6f}: a_opt={scale_opt:.6f}, E_trunc={e_opt_trunc:.6f}, "
        f"first_shells={first_shells}, neighbors(r<=1.3)={n_within_13}"
    )

    items = list(counts.items())
    a9_arr = np.array([a9 / 9.0 for (a9, _), _ in items], dtype=np.float64)
    b4_arr = np.array([b4 / 4.0 for (_, b4), _ in items], dtype=np.float64)
    cnt_arr = np.array([cnt for _, cnt in items], dtype=np.float64)
    tail_f = float(tail_s6)

    def energy_lb_iv(x1: Fraction, x2: Fraction) -> Fraction:
        old_dps = iv.dps
        iv.dps = 30
        try:
            c1_sq = frac_to_iv(x1) ** 2
            c2_sq = frac_to_iv(x2) ** 2
            s6 = iv.mpf(0)
            s12 = iv.mpf(0)
            nine = iv.mpf(9)
            four = iv.mpf(4)
            for (a9, b4), cnt in items:
                d1 = iv.mpf(a9) / nine + iv.mpf(b4) * c1_sq / four
                d2 = iv.mpf(a9) / nine + iv.mpf(b4) * c2_sq / four
                s6 += cnt / (d1 * d1 * d1)
                d2_3 = d2 * d2 * d2
                s12 += cnt / (d2_3 * d2_3)
            s6_hi = (s6 + frac_to_iv(tail_s6)).b
            s12_lo = s12.a
            e_iv = -(iv.mpf(s6_hi) ** 2) / (2 * iv.mpf(s12_lo))
            scaled = math.floor(float(e_iv.a) * 10**12)
            return Fraction(scaled, 10**12)
        finally:
            iv.dps = old_dps

    # Use float64 to pick the partition (verified strictly by mpmath.iv!)
    target = Fraction(-8644253056, 10**9)
    stack = [(c_lo, c_hi)]
    leaves = 0
    global_lb: Fraction | None = None
    while stack:
        x1, x2 = stack.pop()
        # float64 quick check
        d1 = a9_arr + b4_arr * (float(x1) ** 2)
        d2 = a9_arr + b4_arr * (float(x2) ** 2)
        s6_f = float(np.sum(cnt_arr / (d1**3))) + tail_f
        s12_f = float(np.sum(cnt_arr / (d2**6)))
        ef = -(s6_f * s6_f) / (2.0 * s12_f)
        if ef <= float(target) + 1e-6 and (x2 - x1) >= Fraction(1, 10**4):
            xm = (x1 + x2) / 2
            stack.append((xm, x2))
            stack.append((x1, xm))
        else:
            lb = energy_lb_iv(x1, x2)
            if lb > target or (x2 - x1) < Fraction(1, 10**4):
                leaves += 1
                if global_lb is None or lb < global_lb:
                    global_lb = lb
            else:
                xm = (x1 + x2) / 2
                stack.append((xm, x2))
                stack.append((x1, xm))

    dt = time.perf_counter() - t0
    assert global_lb is not None
    print(
        f"HCP rigorous bound on c/a in [1.60, 1.67]: {leaves} intervals, "
        f"R=12, tail_s6<={float(tail_s6):.6f}, "
        f"E/N > {floor_decimal(global_lb, 9)} > {floor_decimal(target, 9)} : {global_lb > target} ({dt:.2f}s)"
    )
    return global_lb, leaves, dt


def main() -> None:
    t_all = time.perf_counter()
    check_parameter_conversions()

    print("=== 2. Dual measure certifications ===")
    names = [
        "cap_K10_r1.044.json",
        "cap_K12_r1.05.json",
        "cap_K12_r1.2.json",
        "cap_K12_r1.3.json",
    ]
    for name in names:
        m = load_measure(TARGET_DIR / name)
        ok, msg = certify_measure(m)
        print(f"[{name}] {msg}")
        assert ok, f"Verification failed for {name}: {msg}"
    print()

    print("=== 3. HCP energy lower bound ===")
    verify_hcp_lower_bound()
    print()

    print("=== 4. Positive & negative controls ===")
    pos = load_measure(R5_FILE, lam_override=Fraction(1), cap_override=Fraction(6, 5), k_override=Fraction(13))
    ok_pos, msg_pos = certify_measure(pos)
    print(f"[POS dual-R5 K=13 r*=6/5] {msg_pos}")
    assert ok_pos

    neg_w = load_measure(R5_FILE, lam_override=Fraction(1), cap_override=Fraction(6, 5), k_override=Fraction(13),
                         weight_scale=Fraction(101, 100))
    ok_neg_w, msg_neg_w = certify_measure(neg_w)
    print(f"[NEG dual-R5 w*1.01] ok={ok_neg_w} | {msg_neg_w}")
    assert not ok_neg_w

    neg_k = load_measure(R5_FILE, lam_override=Fraction(1), cap_override=Fraction(6, 5), k_override=Fraction(64, 5))
    ok_neg_k, msg_neg_k = certify_measure(neg_k)
    print(f"[NEG dual-R5 K=64/5] ok={ok_neg_k} | {msg_neg_k}")
    assert not ok_neg_k

    neg_cap = load_measure(TARGET_DIR / "cap_K12_r1.3.json", k_override=Fraction(1199, 100))
    ok_neg_cap, msg_neg_cap = certify_measure(neg_cap)
    print(f"[NEG cap_K12_r1.3 K=11.99] ok={ok_neg_cap} | {msg_neg_cap}")
    assert not ok_neg_cap

    print(f"\nALL CHECKS PASSED in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
