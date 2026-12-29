#!/usr/bin/env python3
"""Independent pure-stdlib verifier for legacy-1b17f207c82d.

Covers:
1. 3-sample ambient-error confounding, minimal dual witness, rational inverse
   theorem vs u16 boundary, and 4-sample drop criterion on the 1000 C iron slab
   (comparing sigma = 5.67e-8 and CODATA 5.670374419e-8, plus dt refinement).
2. Sparse density of exact integer geometric triples, rounding artifacts,
   complete Newton 1701 canonical 13-entry enumeration (32 triples), and
   fixed-point iteration stagnation / odd-tie rounding boundary.
3. Four zero-radiation (eps = 0) physical counterexamples (natural convection,
   finite ambient reservoir, Bi = 2.0 1D plane-wall PDE + two-mode analogues,
   and latent-heat plateau).
4. Theta-method stability/positivity/aliasing, Euler 2-step errors, and
   static arithmetic checks for pinned kernel/cooling/ (dec4b42).

No third-party dependencies. Runs cleanly under `python -I -B` and `-I -B -O`.
"""

from fractions import Fraction
import math
import sys

U16_MAX = (1 << 16) - 1
U32_MAX = (1 << 32) - 1
U64_MAX = (1 << 64) - 1

NEWTON_1701 = {
    4: 12,
    6: 17,
    8: 24,
    10: 34,
    12: 48,
    13: 57,
    14: 68,
    15: 81,
    16: 96,
    17: 114,
    18: 136,
    19: 161,
    20: 192,
}


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def classify(d0, d1, d2):
    a, b, c = Fraction(d0), Fraction(d1), Fraction(d2)
    if not (0 < c < b < a):
        return "Rejected"
    r0, r1 = b / a, c / b
    if r0 == r1:
        return "Geometric"
    return "RadiativeSuperLinear" if r0 < r1 else "SubGeometric"


def is_geo_above_ambient(t0, t1, t2, ta):
    t0, t1, t2, ta = Fraction(t0), Fraction(t1), Fraction(t2), Fraction(ta)
    return ta < t2 < t1 < t0 and classify(t0 - ta, t1 - ta, t2 - ta) == "Geometric"


def rad_factor(t_k, ta_k):
    return (t_k * t_k + ta_k * ta_k) * (t_k + ta_k)


def strictly_decreasing(n):
    for a in range(1, n + 1):
        for b in range(1, a):
            for c in range(1, b):
                yield a, b, c


def solve_biot_roots(bi, n_roots=50):
    roots = []
    for m in range(n_roots):
        lo = m * math.pi + 1e-12
        hi = (m + 0.5) * math.pi - 1e-12
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if mid * math.tan(mid) < bi:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        require(abs(lam * math.tan(lam) - bi) < 1e-9, f"Biot root {m}")
        roots.append(lam)
    return roots


def eval_slab_theta(roots, xi, fo):
    total = 0.0
    for lam in roots:
        coeff = (2.0 * math.sin(lam)) / (lam + math.sin(lam) * math.cos(lam))
        total += coeff * math.cos(lam * xi) * math.exp(-lam * lam * fo)
    return total


def rk4_iron_slab(h, dt, sample_times, sigma=5.67e-8):
    t_amb = 283.15
    t_cur = 1273.15
    cap = 7870.0 * 450.0 * 0.005  # rho * c * L

    def deriv(temp):
        return -(h * (temp - t_amb) + 0.8 * sigma * (temp ** 4 - t_amb ** 4)) / cap

    steps_per_sec = round(1.0 / dt)
    require(abs(steps_per_sec * dt - 1.0) < 1e-12, f"non-integer steps/s for dt={dt}")
    target = set(sample_times)
    out = {0: t_cur - t_amb}
    max_step = max(sample_times) * steps_per_sec
    for step in range(1, max_step + 1):
        k1 = deriv(t_cur)
        k2 = deriv(t_cur + 0.5 * dt * k1)
        k3 = deriv(t_cur + 0.5 * dt * k2)
        k4 = deriv(t_cur + dt * k3)
        t_cur += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if step % steps_per_sec == 0:
            sec = step // steps_per_sec
            if sec in target:
                out[sec] = t_cur - t_amb
    return out


def verify_section_1():
    # 1.1 Ambient-error confounding on [0..20]^3
    pos_shifts = 0
    neg_shifts = 0
    dual_witnesses = []
    for d0, d1, d2 in strictly_decreasing(20):
        disc = d1 * d1 - d0 * d2
        if disc == 0:
            for s in range(1, 21):
                e1_sq_minus_e0e2 = -s * (d0 + d2 - 2 * d1)
                require(e1_sq_minus_e0e2 < 0, "AM-GM identity failed")
                require(classify(d0 + s, d1 + s, d2 + s) == "RadiativeSuperLinear", "pos shift")
                pos_shifts += 1
            for s in range(1, d2):
                require(classify(d0 - s, d1 - s, d2 - s) == "SubGeometric", "neg shift")
                neg_shifts += 1
        elif disc < 0:
            for s in range(1, d2):
                if is_geo_above_ambient(d0, d1, d2, s):
                    dual_witnesses.append((d0, d1, d2, s))

    min_d0 = min(w[0] for w in dual_witnesses)
    min_duals = [w for w in dual_witnesses if w[0] == min_d0]
    require(pos_shifts == 220 and neg_shifts == 29, f"shift counts {(pos_shifts, neg_shifts)}")
    require(min_duals == [(5, 3, 2, 1)], f"min duals {min_duals}")
    require(classify(100, 60, 40) == "RadiativeSuperLinear" and is_geo_above_ambient(100, 60, 40, 20), "Error B")

    # 1.3 Rational inverse theorem & u16 boundary
    def cube_inverse_counts(n):
        total_rad = 0
        int_s = 0
        for a, b, c in strictly_decreasing(n):
            if b * b < a * c:
                total_rad += 1
                denom = a + c - 2 * b
                num = a * c - b * b
                s_star = Fraction(num, denom)
                r_star = Fraction(b - c, a - b)
                require(denom > 0 and 0 < s_star < c and 0 < r_star < 1, f"bounds {(a, b, c)}")
                require(classify(a - s_star, b - s_star, c - s_star) == "Geometric", f"geo {(a, b, c)}")
                if s_star.denominator == 1:
                    int_s += 1
        return total_rad, int_s, total_rad - int_s

    inv20 = cube_inverse_counts(20)
    inv100 = cube_inverse_counts(100)
    require(inv20 == (358, 74, 284), f"inv20 {inv20}")
    require(inv100 == (53578, 4100, 49478), f"inv100 {inv100}")

    scaled_examples = []
    for (a, b, c), exp_s, exp_r in [((6, 3, 2), Fraction(3, 2), Fraction(1, 3)),
                                    ((990, 472, 324), Fraction(1324, 5), Fraction(2, 7))]:
        denom = a + c - 2 * b
        num = a * c - b * b
        s_star = Fraction(num, denom)
        r_star = Fraction(b - c, a - b)
        k = denom // math.gcd(num, denom)
        require(s_star == exp_s and r_star == exp_r, f"example {(a, b, c)}")
        require(k == s_star.denominator and k * a <= U16_MAX, f"u16 rescale {(a, b, c)}")
        require(is_geo_above_ambient(k * a, k * b, k * c, s_star.numerator), f"scaled geo {(a, b, c)}")
        scaled_examples.append(((a, b, c), str(s_star), str(r_star), (k * a, k * b, k * c), s_star.numerator))

    # 1.4 4-sample drop criterion & RK4 1000 C iron slab
    times = (0, 200, 400, 600)
    rk_coarse = rk4_iron_slab(10.0, 0.01, times, sigma=5.67e-8)
    rk_fine = rk4_iron_slab(10.0, 0.001, times, sigma=5.67e-8)
    rk_codata = rk4_iron_slab(10.0, 0.01, times, sigma=5.670374419e-8)
    step_diff = max(abs(rk_coarse[t] - rk_fine[t]) for t in times)
    codata_diff = max(abs(rk_coarse[t] - rk_codata[t]) for t in times)

    y0, y1, y2, y3 = (rk_fine[t] for t in times)
    s_unrnd = (y0 * y2 - y1 * y1) / (y0 + y2 - 2.0 * y1)
    r_unrnd = (y1 - y2) / (y0 - y1)
    y3_fake = s_unrnd + (y2 - s_unrnd) * r_unrnd
    err_600 = y3_fake - y3

    rounded_y = tuple(round(v) for v in (y0, y1, y2, y3))
    drops_from_rounded = (rounded_y[0] - rounded_y[1], rounded_y[1] - rounded_y[2], rounded_y[2] - rounded_y[3])
    exact_drops = (y0 - y1, y1 - y2, y2 - y3)
    rounded_exact_drops = tuple(round(v) for v in exact_drops)

    # Pure Newtonian control (eps = 0 -> drops are geometric)
    t_ctrl = [990.0 * math.exp(-0.003 * t) + 25.0 for t in times]
    d_ctrl = [t_ctrl[i] - t_ctrl[i + 1] for i in range(3)]
    ctrl_ratio_diff = abs((d_ctrl[1] / d_ctrl[0]) - (d_ctrl[2] / d_ctrl[1]))

    require(step_diff < 1e-10, f"step_diff {step_diff}")
    require(rounded_y == (990, 472, 324, 244), f"rounded_y {rounded_y}")
    require(drops_from_rounded == (518, 148, 80), f"drops_from_rounded {drops_from_rounded}")
    require(rounded_exact_drops == (518, 148, 81), f"rounded_exact_drops {rounded_exact_drops}")
    require(classify(*drops_from_rounded) == "RadiativeSuperLinear", "drops_from_rounded class")
    require(classify(*rounded_exact_drops) == "RadiativeSuperLinear", "rounded_exact_drops class")
    require(ctrl_ratio_diff < 1e-14, "shifted Newtonian drop control")

    print("[1] Ambient confounding & RK4 iron slab")
    print(f"    positive_shifts={pos_shifts}, negative_shifts={neg_shifts}, min_dual={min_duals[0][:3]}@s={min_duals[0][3]}")
    print(f"    inv_cube(20)={inv20}, inv_cube(100)={inv100}")
    for orig, ss, rs, scaled, ss_num in scaled_examples:
        print(f"    rescale {orig}: s*={ss}, r*={rs} -> {scaled}@{ss_num}")
    print(f"    RK4 dt=0.01 vs 0.001 max_diff={step_diff:.2e} K; sigma=5.67e-8 vs CODATA max_diff={codata_diff:.2e} K")
    print(f"    unrounded_y=({y0:.4f}, {y1:.4f}, {y2:.4f}, {y3:.4f}) K")
    print(f"    s_unrnd={s_unrnd:.6f} K, y3_fake={y3_fake:.6f} K, fake_err_at_600s={err_600:+.6f} K")
    print(f"    rounded_y={rounded_y}, drops_of_rounded={drops_from_rounded}, rounded_exact_drops={rounded_exact_drops}")
    print(f"    newtonian_shifted_drop_control_ratio_diff={ctrl_ratio_diff:.2e}")


def verify_section_2():
    # 2.1 Sparse density & rounding
    dens = []
    for n, expected_geo in ((20, 11), (100, 105)):
        total = n * (n - 1) * (n - 2) // 6
        param_set = {
            (m * q * q, m * p * q, m * p * p)
            for q in range(2, math.isqrt(n) + 1)
            for p in range(1, q)
            if math.gcd(p, q) == 1
            for m in range(1, n // (q * q) + 1)
        }
        brute_set = {(a, b, c) for a, b, c in strictly_decreasing(n) if b * b == a * c}
        require(param_set == brute_set and len(param_set) == expected_geo, f"density {n}")
        dens.append((expected_geo, total, 100.0 * expected_geo / total))

    r_23_floor = tuple(math.floor(Fraction(100) * (Fraction(2, 3) ** k)) for k in range(3))
    r_23_round = tuple(round(Fraction(100) * (Fraction(2, 3) ** k)) for k in range(3))
    require(r_23_floor == (100, 66, 44) and classify(*r_23_floor) == "RadiativeSuperLinear", "2/3 floor")
    require(r_23_round == (100, 67, 44) and classify(*r_23_round) == "SubGeometric", "2/3 round")

    e_raw = tuple(9.0 * (math.exp(-1.0) ** k) for k in range(3))
    e_rnd = tuple(round(v) for v in e_raw)
    w_raw = tuple(36.0 * ((2.0 ** -0.25) ** k) for k in range(3))
    w_rnd = tuple(round(v) for v in w_raw)
    require(e_rnd == (9, 3, 1) and classify(*e_rnd) == "Geometric", "e^-1 rounded")
    require(w_rnd == (36, 30, 25) and classify(*w_rnd) == "Geometric", "2^-1/4 rounded")

    # 2.2 Complete Newton 1701 enumeration (13 entries)
    for g, val in NEWTON_1701.items():
        require(val == round(12.0 * (2.0 ** (g / 4.0 - 1.0))), f"Newton formula at g={g}")
    keys = sorted(NEWTON_1701, reverse=True)
    by_step = {}
    for step in range(1, max(keys) - min(keys) + 1):
        triples = [
            (NEWTON_1701[k], NEWTON_1701[k - step], NEWTON_1701[k - 2 * step])
            for k in keys
            if (k - step) in NEWTON_1701 and (k - 2 * step) in NEWTON_1701
        ]
        if triples:
            by_step[step] = triples

    def tally(triples):
        return (
            sum(classify(*t) == "Geometric" for t in triples),
            sum(classify(*t) == "RadiativeSuperLinear" for t in triples),
            sum(classify(*t) == "SubGeometric" for t in triples),
        )

    all_triples = [t for ts in by_step.values() for t in ts]
    whole_triples = [t for s, ts in by_step.items() if s % 4 == 0 for t in ts]
    frac_triples = [t for s, ts in by_step.items() if s % 4 != 0 for t in ts]
    q_triples = by_step[1]
    h_triples = by_step[2]

    t_all, t_whole, t_frac = tally(all_triples), tally(whole_triples), tally(frac_triples)
    t_q, t_h = tally(q_triples), tally(h_triples)
    t_qh = tuple(a + b for a, b in zip(t_q, t_h))
    require(len(all_triples) == 32 and t_all == (6, 13, 13), f"Newton all {t_all}")
    require(len(whole_triples) == 6 and t_whole == (6, 0, 0), f"Newton whole {t_whole}")
    require(len(frac_triples) == 26 and t_frac == (0, 13, 13), f"Newton frac {t_frac}")
    require(t_q == (0, 4, 3) and t_h == (0, 4, 5) and t_qh == (0, 8, 8), f"Newton q/h {(t_q, t_h)}")

    # 2.3 Fixed-point iteration & odd-tie boundary
    d_floor = d_ceil = d_half_up = d_half_even = 100
    floor_zero_step = None
    for step in range(1, 501):
        d_floor = (d_floor * 99) // 100
        if d_floor == 0 and floor_zero_step is None:
            floor_zero_step = step
        d_ceil = (d_ceil * 99 + 99) // 100
        d_half_up = (d_half_up * 99 + 50) // 100
        d_half_even = round(Fraction(d_half_even * 99, 100))
    exact_100 = 100.0 * (0.99 ** 100)
    require((floor_zero_step, d_ceil, d_half_up, d_half_even) == (100, 99, 50, 50), "fixed-point")
    require(round(Fraction(1, 2)) == 0 and (1 * 1 + 1) // 2 == 1, "odd tie")

    print("[2] Density, rounding, Newton 1701 (13 entries), and stagnation")
    print(f"    density[0..20]={dens[0][0]}/{dens[0][1]} ({dens[0][2]:.4f}%), density[0..100]={dens[1][0]}/{dens[1][1]} ({dens[1][2]:.4f}%)")
    print(f"    r=2/3 from 100: floor={r_23_floor}->Rad, round={r_23_round}->Sub")
    print(f"    e^-1 from 9: ({e_raw[0]:.3f}, {e_raw[1]:.3f}, {e_raw[2]:.3f})->{e_rnd} (Geo, 1/3 != e^-1)")
    print(f"    2^-1/4 from 36: ({w_raw[0]:.3f}, {w_raw[1]:.3f}, {w_raw[2]:.3f})->{w_rnd} (Geo, 5/6 != 2^-1/4)")
    print(f"    Newton 1701: all={t_all}(32), whole={t_whole}(6), frac={t_frac}(26), q={t_q}(7), h={t_h}(9), q+h={t_qh}(16)")
    print(f"    Newton whole triples: {whole_triples}")
    print(f"    99/100 from 100: floor=0@{floor_zero_step} (exact={exact_100:.6f}), ceil={d_ceil}, half_up={d_half_up}, half_even={d_half_even}")
    print(f"    tie(1/2): half_even={round(Fraction(1, 2))}, half_up={(1 + 1) // 2}")


def verify_section_3():
    # 3A Laminar natural convection (h ~ dT^0.25, eps = 0)
    x0 = Fraction(1, 6)
    kappa = Fraction(2, 3)
    c3a = tuple((x0 + kappa * t / 4) ** -4 for t in (0, 1, 2))
    require(c3a == (1296, 81, 16) and classify(*c3a) == "RadiativeSuperLinear", "3A")

    # 3B Finite ambient reservoir (C1 = C2, relative to initial T_res(0))
    c3b = tuple(4 * (Fraction(1, 2) ** n) + 4 for n in range(3))
    require(c3b == (8, 6, 5) and classify(*c3b) == "RadiativeSuperLinear" and is_geo_above_ambient(*c3b, 4), "3B")

    # 3C High-Biot 1D plane wall (Bi = 2.0, 50 roots) + two-mode analogues
    roots = solve_biot_roots(2.0, 50)
    surf = tuple(round(eval_slab_theta(roots, 1.0, fo) * 10000) for fo in (0.02, 0.12, 0.22))
    cent = tuple(round(eval_slab_theta(roots, 0.0, fo) * 10000) for fo in (0.02, 0.12, 0.22))
    late_vals = [eval_slab_theta(roots, 1.0, fo) for fo in (1.0, 1.2, 1.4)]
    asymp_ratio = math.exp(-(roots[0] ** 2) * 0.2)
    r_l1, r_l2 = late_vals[1] / late_vals[0], late_vals[2] / late_vals[1]
    two_rad = tuple(2 * (Fraction(1, 2) ** n) + 8 * (Fraction(1, 4) ** n) for n in range(3))
    two_sub = tuple(12 * (Fraction(2, 3) ** n) - 3 * (Fraction(1, 3) ** n) for n in range(3))
    require(surf == (7466, 5287, 4441) and classify(*surf) == "RadiativeSuperLinear", "3C surf")
    require(cent == (10000, 9777, 9003) and classify(*cent) == "SubGeometric", "3C cent")
    require(abs(roots[0] - 1.076874) < 1e-6 and abs(asymp_ratio - 0.7930004289) < 1e-9, "3C lambda1")
    require(two_rad == (10, 3, 1) and classify(*two_rad) == "RadiativeSuperLinear", "3C 2m rad")
    require(two_sub == (9, 7, 5) and classify(*two_sub) == "SubGeometric", "3C 2m sub")

    # 3D Latent-heat plateau (d0 = 64, d_m = 16 on [1, 3.5], k = ln 4)
    def latent(t):
        if t <= 1.0:
            return 64.0 * (4.0 ** (-t))
        if t <= 3.5:
            return 16.0
        return 16.0 * (4.0 ** (-(t - 3.5)))

    lat_results = []
    for dt, expected_tri, expected_cls in [
        (1.0, (64, 16, 16), "Rejected"),
        (2.0, (64, 16, 8), "RadiativeSuperLinear"),
        (2.25, (64, 16, 4), "Geometric"),
        (2.5, (64, 16, 2), "SubGeometric"),
    ]:
        vals = [latent(k * dt) for k in range(3)]
        tri = tuple(round(v) for v in vals)
        require(all(abs(v - r) < 1e-12 for v, r in zip(vals, tri)), f"3D exactness {dt}")
        require(tri == expected_tri and classify(*tri) == expected_cls, f"3D {dt}")
        lat_results.append((dt, tri, expected_cls))

    print("[3] Four zero-radiation (eps = 0) counterexamples")
    print(f"    3A natural convection: {tuple(int(x) for x in c3a)} -> {classify(*c3a)}")
    print(f"    3B finite reservoir:   {tuple(int(x) for x in c3b)} -> {classify(*c3b)} (above Ta=4 -> Geo)")
    print(f"    3C Bi=2.0 lambda_1={roots[0]:.6f}, surf={surf}->Rad, cent={cent}->Sub")
    print(f"       late ratios=({r_l1:.7f}, {r_l2:.7f}) -> asymp={asymp_ratio:.10f}")
    print(f"       two-mode: rad={tuple(int(x) for x in two_rad)}, sub={tuple(int(x) for x in two_sub)}")
    print(f"    3D latent plateau: {lat_results}")


def verify_section_4():
    def r_theta(theta, z):
        return (1 - (1 - theta) * z) / (1 + theta * z)

    rcn = r_theta(Fraction(1, 2), Fraction(6))
    ree = r_theta(Fraction(0), Fraction(3, 2))
    seq = [16 * (rcn ** k) for k in range(5)]
    even_sub = (seq[0], seq[2], seq[4])
    require(rcn == ree == Fraction(-1, 2), "CN/EE -1/2")
    require(seq == [16, -8, 4, -2, 1] and classify(*even_sub) == "Geometric", "aliasing")

    r_ee_half = r_theta(Fraction(0), Fraction(1, 2))
    r_ie_one = r_theta(Fraction(1), Fraction(1))
    gs = tuple(16 * (r_ee_half ** k) for k in range(3))
    err_ee = float(gs[2]) / (16.0 * math.exp(-1.0)) - 1.0
    err_ie = float(gs[2]) / (16.0 * math.exp(-2.0)) - 1.0
    require(r_ee_half == r_ie_one == Fraction(1, 2) and gs == (16, 8, 4), "EE/IE")
    require(abs(err_ee + 0.3204) < 1e-4 and abs(err_ie - 0.8473) < 1e-4, "Euler errors")

    # Kernel arithmetic & monotonicity checks
    ov_add = 40000 + 30000
    ov_rad = rad_factor(1600, 283)
    rf_00 = rad_factor(0, 0)
    rf_eq = rad_factor(283, 283)
    rf_heat = rad_factor(283, 1273)
    rf_cool = rad_factor(1273, 283)
    ov_shift = 40000 + 27315
    require(ov_add == 70000 > U16_MAX, "add overflow")
    require(ov_rad == 4971287587 > U32_MAX and ov_rad <= U64_MAX, "rad u32 overflow")
    require(rf_00 == 0 and rf_eq == 90660748 and rf_heat == rf_cool == 2646161608, "rad_factor values")
    require(4 * (U16_MAX ** 3) <= U64_MAX, "rad_factor u64 bound")
    require(ov_shift == 67315 > U16_MAX, "u16 shift overflow")
    for t in (0, 283, 500, 1273):
        deriv_poly = 3 * t * t + 2 * t * 283 + 283 * 283
        diff = rad_factor(t + 1, 283) - rad_factor(t, 283)
        require(deriv_poly > 0 and diff > 0, f"monotonicity at T={t}")

    print("[4] Theta-method and kernel/cooling arithmetic")
    print(f"    CN(6)=EE(3/2)={rcn}, seq={[int(x) for x in seq]}, even={tuple(int(x) for x in even_sub)}->Geo")
    print(f"    EE(1/2)=IE(1)={r_ee_half}, seq={tuple(int(x) for x in gs)}, 2-step err: EE={err_ee*100:+.2f}%, IE={err_ie*100:+.2f}%")
    print(f"    40000+30000={ov_add}>u16_max({U16_MAX}); rad_factor(1600,283)={ov_rad}>u32_max({U32_MAX})")
    print(f"    rad_factor(0,0)={rf_00}, (283,283)={rf_eq}, (283,1273)==(1273,283)=={rf_heat}")
    print(f"    shift 40000+27315={ov_shift}>u16_max({U16_MAX}); rad_factor(1273,283)/(4*283^3)={rf_cool/rf_eq:.4f}x")
    print("    ALL CHECKS PASSED")


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")
    verify_section_1()
    verify_section_2()
    verify_section_3()
    verify_section_4()


if __name__ == "__main__":
    main()
