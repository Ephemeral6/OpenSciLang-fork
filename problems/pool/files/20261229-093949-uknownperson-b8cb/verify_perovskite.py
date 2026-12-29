"""Independent verification of Terada et al. (2022) Photonics 9(11), 791 Table 1
tolerance factors, feasible ionic-radius intervals, and J-V power-conversion
consistency (standard library only)."""

import math

# Table 1 data transcribed from Photonics 9(11), 791 (2022) HTML:
# (x_EABr, x_KI, Jsc [mA/cm2], Voc [V], FF, eta [%], eta_ave [%], t_printed)
TABLE1 = [
    (0.0, 0.00, 22.9, 0.789, 0.516, 9.33, 8.11, 0.912),
    (0.1, 0.05, 17.5, 0.830, 0.593, 8.63, 6.76, 0.919),
    (0.2, 0.05, 19.5, 0.864, 0.665, 11.22, 9.46, 0.933),
    (0.3, 0.05, 21.0, 0.942, 0.649, 12.88, 11.11, 0.947),
    (0.4, 0.05, 15.5, 0.815, 0.586, 7.38, 6.04, 0.961),
    (0.5, 0.05, 14.3, 0.757, 0.440, 4.77, 3.25, 0.975),
]

TOL_HALF = 0.0005  # half of 0.001 printing precision for t


def goldschmidt_t(x, r_ma, r_ea, r_k, r_pb=1.19, r_i=2.20, r_br=1.96):
    if not (0.0 <= x <= 0.95):
        raise ValueError(f"x={x} outside nominal [0, 0.95] domain")
    kk = 0.05 if x > 0.0 else 0.0
    r_a = (1.0 - kk - x) * r_ma + x * r_ea + kk * r_k
    r_x = (1.0 - x) * r_i + x * r_br
    return (r_a + r_x) / (math.sqrt(2.0) * (r_pb + r_x))


def affine_interval(fn, subset):
    """Exact feasible interval [lo, hi] for a 1D parameter where fn(x, r) is affine in r."""
    lo, hi = -1e9, 1e9
    for row in subset:
        x, t_obs = row[0], row[7]
        b = fn(x, 0.0)
        s = fn(x, 1.0) - b
        if s == 0.0:
            if abs(b - t_obs) > TOL_HALF:
                return None
            continue
        r1 = (t_obs - TOL_HALF - b) / s
        r2 = (t_obs + TOL_HALF - b) / s
        lo = max(lo, min(r1, r2))
        hi = min(hi, max(r1, r2))
    if lo > hi:
        return None
    return lo, hi


def k138_exact_feasibility():
    """Analytically prove whether r_K = 1.38 A admits ANY (r_MA, r_EA) fitting all 6 rows
    by Fourier-Motzkin elimination of r_EA against the exact x=0 r_MA interval."""
    ma_lo, ma_hi = affine_interval(lambda x, m: goldschmidt_t(x, m, 0.0, 0.0), TABLE1[:1])
    # For each row x > 0: L_i(r_MA) <= r_EA <= U_i(r_MA), both linear in r_MA
    # Eliminate r_EA: for every pair (i, j), L_i(r_MA) <= U_j(r_MA)
    lowers = []  # (slope, intercept)
    uppers = []
    for row in TABLE1[1:]:
        x, t_obs = row[0], row[7]
        denom = math.sqrt(2.0) * (1.19 + (1.0 - x) * 2.20 + x * 1.96)
        r_x = (1.0 - x) * 2.20 + x * 1.96
        rhs_lo = (t_obs - TOL_HALF) * denom - r_x - 0.05 * 1.38
        rhs_hi = (t_obs + TOL_HALF) * denom - r_x - 0.05 * 1.38
        c_ma = 0.95 - x
        # c_ma * r_MA + x * r_EA in [rhs_lo, rhs_hi]
        lowers.append((-c_ma / x, rhs_lo / x))
        uppers.append((-c_ma / x, rhs_hi / x))
    # Intersect with [ma_lo, ma_hi]
    r_lo, r_hi = ma_lo, ma_hi
    for s1, b1 in lowers:
        for s2, b2 in uppers:
            # s1*m + b1 <= s2*m + b2  <=>  (s1 - s2)*m <= b2 - b1
            a = s1 - s2
            c = b2 - b1
            if abs(a) < 1e-15:
                if c < -1e-15:
                    return False, (ma_lo, ma_hi), None, (c,)
            elif a > 0:
                r_hi = min(r_hi, c / a)
            else:
                r_lo = max(r_lo, c / a)
    if r_lo > r_hi:
        return False, (ma_lo, ma_hi), (r_lo, r_hi), None
    return True, (ma_lo, ma_hi), (r_lo, r_hi), None


def main():
    print("== 1. Nominal-composition reproduction of Table 1 tolerance factors ==")
    for row in TABLE1:
        x, t_obs = row[0], row[7]
        t_calc = goldschmidt_t(x, 2.17, 2.74, 1.64)
        diff = t_calc - t_obs
        ok = abs(diff) <= TOL_HALF
        assert ok, (x, t_calc, t_obs)
        print(f"x={x:.1f}: t_printed={t_obs:.3f}, t_calc={t_calc:.6f}, diff={diff:+.6f}, within_0.0005={ok}")

    # Alternative parameter set check
    alt_ok = all(abs(goldschmidt_t(r[0], 2.174, 2.74, 1.58) - r[7]) <= TOL_HALF for r in TABLE1)
    assert alt_ok
    print(f"alternative (MA=2.174, EA=2.74, K=1.58) fits all 6 rows: {alt_ok}")

    print("\n== 2. Exact affine feasible intervals (inward-rounded 4 decimals) ==")
    ma_iv = affine_interval(lambda x, m: goldschmidt_t(x, m, 0.0, 0.0), TABLE1[:1])
    k_iv = affine_interval(lambda x, k: goldschmidt_t(x, 2.17, 2.74, k), TABLE1)
    ea_iv = affine_interval(lambda x, e: goldschmidt_t(x, 2.17, e, 1.64), TABLE1)
    print(f"r_MA (from x=0):                 [{ma_iv[0]:.6f}, {ma_iv[1]:.6f}] A "
          f"(inward: [{math.ceil(ma_iv[0]*1e4)/1e4:.4f}, {math.floor(ma_iv[1]*1e4)/1e4:.4f}])")
    print(f"r_K  (MA=2.17, EA=2.74):         [{k_iv[0]:.6f}, {k_iv[1]:.6f}] A "
          f"(inward: [{math.ceil(k_iv[0]*1e4)/1e4:.4f}, {math.floor(k_iv[1]*1e4)/1e4:.4f}])")
    print(f"r_EA (MA=2.17, K=1.64):          [{ea_iv[0]:.6f}, {ea_iv[1]:.6f}] A "
          f"(inward: [{math.ceil(ea_iv[0]*1e4)/1e4:.4f}, {math.floor(ea_iv[1]*1e4)/1e4:.4f}])")

    # Joint K feasibility over ALL r_MA in x=0 window and ANY r_EA (check exact 6-row LP via pairwise elimination)
    print("\n== 3. Negative controls: MA=2.16 A, six-coordinate K=1.38 A, out-of-domain x ==")
    t_ma216 = goldschmidt_t(0.0, 2.16, 0.0, 0.0)
    print(f"MA=2.16 A at x=0: t={t_ma216:.6f} vs printed 0.912 (diff={t_ma216-0.912:+.6f}) -> REJECTED")
    assert abs(t_ma216 - 0.912) > TOL_HALF

    feas, _, bound, _ = k138_exact_feasibility()
    assert not feas
    print(f"Exact Fourier-Motzkin test for K=1.38 A over continuous MA window: feasible={feas}, r_MA_interval={bound} -> REJECTED")

    for bad_x in (-0.1, 0.96):
        try:
            goldschmidt_t(bad_x, 2.17, 2.74, 1.64)
            raise AssertionError(f"accepted bad x={bad_x}")
        except ValueError:
            print(f"REJECTED out-of-domain x={bad_x}")

    # Also compute exact 1D feasible interval of r_K allowing r_MA in x=0 window and free r_EA?
    # Print the K bounds when fixing MA at window endpoints and EA=2.74
    for ma_test in (ma_iv[0], ma_iv[1]):
        k_sub = affine_interval(lambda x, k: goldschmidt_t(x, ma_test, 2.74, k), TABLE1)
        print(f"  K interval at MA={ma_test:.6f}, EA=2.74: {None if k_sub is None else (round(k_sub[0],4), round(k_sub[1],4))}")

    print("\n== 4. Eta vs Jsc * Voc * FF / (100 mW/cm^2) consistency ==")
    for row in TABLE1:
        x, _, j, v, ff, eta, eta_ave, _ = row
        prod = j * v * ff
        lo = (j - 0.05) * (v - 0.0005) * (ff - 0.0005)
        hi = (j + 0.05) * (v + 0.0005) * (ff + 0.0005)
        ok = (lo <= eta + 0.005) and (eta - 0.005 <= hi)
        assert ok
        print(f"x={x:.1f}: J*V*FF={prod:.4f}%, range=[{lo:.4f}, {hi:.4f}]%, eta_printed={eta:.2f}%, "
              f"eta_ave={eta_ave:.2f}%, compatible={ok}")
    print(f"x=0.3 best vs avg: 12.88 / 11.11 = {12.88/11.11:.4f} ({(12.88/11.11-1)*100:+.2f}%)")

    ts = [r[7] for r in TABLE1]
    etas = [r[5] for r in TABLE1]
    assert ts == sorted(ts) and TABLE1[etas.index(max(etas))][0] == 0.3 and TABLE1[etas.index(min(etas))][0] == 0.5
    print(f"t monotonically increases with x ({ts[0]}->{ts[-1]}); eta peaks at x=0.3 (12.88%) and is lowest at x=0.5 (4.77%)")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
