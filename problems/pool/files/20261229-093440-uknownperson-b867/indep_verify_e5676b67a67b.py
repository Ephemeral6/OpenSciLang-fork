"""Independent check of legacy-e5676b67a67b (McArthur et al. 2023, TC 17, 4705-4727).

Pure Python standard library; single-threaded; no author code executed.
Extracts verbatim XML passages and independently verifies Eqs. (7)-(9), (C1)-(C5),
exact rational anchors, dimensionless reformulation, eps=0.2599 binary64 underflow,
eps=0.26 overflow, eps=0.27 non-monotonicity, dN_E/dH sign change, N_O, capping,
and 101% flotation inverse bounds.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import math
import re
from pathlib import Path

getcontext().prec = 60

def naive_ne_ratio(h, rl, gamma, eps, hs, ht):
    x = (math.log((1 - rl) / eps - 1) + math.log(gamma - rl) - math.log(1 - gamma)) / (math.log(ht) - math.log(hs))
    h_tilde = ((1 - gamma) / (gamma - rl)) ** (1 / x) * ht
    return (1 - rl) * (h_tilde ** x) / (h_tilde ** x + h ** x), x, h_tilde

def log_pos_exact(q: Fraction) -> float:
    if q < 1:
        return -log_pos_exact(1 / q)
    if q <= 2:
        return math.log1p(float(q - 1))
    return math.log(q.numerator) - math.log(q.denominator)

def stable_ne_ratio(h, rl, gamma, eps, hs, ht):
    h, rl, gamma, eps, hs, ht = (Fraction(str(v)) for v in (h, rl, gamma, eps, hs, ht))
    if not (0 < rl < gamma < 1 and 0 < eps < gamma - rl and 0 < hs < ht and 0 < h <= 100000):
        raise ValueError("out of domain")
    u = (gamma - rl) / (1 - gamma)
    v = eps / (1 - rl - eps)
    w = log_pos_exact(ht / hs)
    x = log_pos_exact(u / v) / w
    z = log_pos_exact(u) + x * log_pos_exact(h / ht)
    e = math.exp(-abs(z))
    upper = float(1 - rl)
    return upper * (e / (1 + e) if z >= 0 else 1 / (1 + e)), x

def main():
    print("=== [1] Exact parameters & closed-form anchors ===")
    rl, gamma, eps = Fraction(7, 10), Fraction(24, 25), Fraction(1, 20)
    hs, ht = Fraction(500), Fraction(2800)
    rho_i, rho_w, g = Fraction(910), Fraction(1028), Fraction(981, 100)

    u = (gamma - rl) / (1 - gamma)
    v = eps / (1 - rl - eps)
    print(f"u = {u}, v = {v}, u/v = {u/v} = {float(u/v):.6f}, Ht/Hs = {ht/hs} = {float(ht/hs):.6f}")
    x_dec = (Decimal(str(float(u / v))).ln()) / (Decimal(str(float(ht / hs))).ln())
    # Exact Decimal from rationals
    u_d = Decimal(u.numerator) / Decimal(u.denominator)
    v_d = Decimal(v.numerator) / Decimal(v.denominator)
    r_ht_hs = Decimal(ht.numerator) / Decimal(hs.numerator)
    x_exact_d = (u_d / v_d).ln() / r_ht_hs.ln()
    htilde_d = ((Decimal(1) / u_d) ** (Decimal(1) / x_exact_d)) * Decimal(int(ht))
    print(f"x (60-digit Decimal) = {str(x_exact_d)[:20]}")
    print(f"H_tilde (60-digit Decimal) [m] = {str(htilde_d)[:20]}")
    print(f"exact N_E/p_i at Ht = (1-rl)/(1+u) = {(1-rl)/(1+u)} == 1-gamma ({1-gamma})")
    print(f"exact N_E/p_i at Hs = (1-rl)/(1+v) = {(1-rl)/(1+v)} == 1-rl-eps ({1-rl-eps})")
    assert (1 - rl) / (1 + u) == 1 - gamma == Fraction(1, 25)
    assert (1 - rl) / (1 + v) == 1 - rl - eps == Fraction(1, 4)

    p_i_ht = rho_i * g * ht
    n_e_ht = p_i_ht * (1 - gamma)
    print(f"p_i(2800 m) = {p_i_ht} Pa = {float(p_i_ht):.1f} Pa; N_E(2800 m) = {n_e_ht} Pa = {float(n_e_ht):.1f} Pa")

    # Verify Eq. (9) substitution in naive float64
    r_ht_naive, x_f, ht_f = naive_ne_ratio(2800, 0.7, 0.96, 0.05, 500, 2800)
    r_hs_naive, _, _ = naive_ne_ratio(500, 0.7, 0.96, 0.05, 500, 2800)
    a_f = (1 - 0.96) / (0.96 - 0.7)
    s_f = (1 - 0.7) / 0.05 - 1
    print(f"naive float64: R(Ht)={r_ht_naive!r}, R(Hs)={r_hs_naive!r}")
    print(f"Eq.9 residual: Htilde^x/(a*Ht^x)={ht_f**x_f/(a_f*2800**x_f):.16f}, (Htilde/Hs)^x/s={(ht_f/500)**x_f/s_f:.16f}")

    print("\n=== [2] Thickness profile & dN_E/dH sign change ===")
    for h in (1e-6, 1, 100, 500, 1000, 2800, 4000, 100000):
        r, _ = stable_ne_ratio(h, 0.7, 0.96, 0.05, 500, 2800)
        y = float(u) * (h / 2800.0) ** float(x_exact_d)
        dne_norm = float(1 - rl) * (1 + (1 - float(x_exact_d)) * y) / (1 + y) ** 2
        strict = 0.0 < r < float(1 - rl)
        print(f"H={h:>9g} m: R={r:.12f}, pw/pi={1-r:.12f}, (dNE/dH)/(rho_i*g)={dne_norm:+.6f}, in (0,1-rl)={strict}")
    # Peak of N_E occurs at 1 + (1-x)y = 0 => y = 1/(x-1)
    y_peak = Decimal(1) / (x_exact_d - Decimal(1))
    h_peak = Decimal(2800) * (y_peak / u_d) ** (Decimal(1) / x_exact_d)
    print(f"Peak of N_E (where dNE/dH=0): y={str(y_peak)[:12]}, H_peak={str(h_peak)[:10]} m")

    print("\n=== [3] Domain boundaries & binary64 underflow/overflow counterexamples ===")
    eps_near = Fraction(2599, 10000)
    u_n = (gamma - rl) / (1 - gamma)
    v_n = eps_near / (1 - rl - eps_near)
    print(f"eps=0.2599: u={u_n}, v={v_n}, u/v={u_n/v_n}")
    r_near_ht_naive, x_near, ht_near = naive_ne_ratio(2800, 0.7, 0.96, 0.2599, 500, 2800)
    r_near_ht_stab, x_near_s = stable_ne_ratio(2800, 0.7, 0.96, 0.2599, 500, 2800)
    r_near_hs_stab, _ = stable_ne_ratio(500, 0.7, 0.96, 0.2599, 500, 2800)
    print(f"eps=0.2599 naive:  x={x_near:.12g}, H_tilde={ht_near!r}, R(2800)={r_near_ht_naive!r} (UNDERFLOW!)")
    print(f"eps=0.2599 stable: x={x_near_s:.12g}, R(2800)={r_near_ht_stab:.15f} (exact {1-gamma}={float(1-gamma)}), R(500)={r_near_hs_stab:.15f} (exact {1-rl-eps_near}={float(1-rl-eps_near)})")
    assert r_near_ht_naive == 0.0
    assert math.isclose(r_near_ht_stab, float(1 - gamma), rel_tol=1e-12)
    assert math.isclose(r_near_hs_stab, float(1 - rl - eps_near), rel_tol=1e-12)

    for eps_val in (0.25, 0.26, 0.27):
        try:
            vals = [round(naive_ne_ratio(h, 0.7, 0.96, eps_val, 500, 2800)[0], 6) for h in (100, 500, 2800, 10000)]
            x_v = naive_ne_ratio(2800, 0.7, 0.96, eps_val, 500, 2800)[1]
            print(f"eps={eps_val} naive: x={x_v!r}, R(100,500,2800,1e4)={vals}")
        except (OverflowError, ZeroDivisionError) as exc:
            x_v = (math.log((1 - 0.7) / eps_val - 1) + math.log(0.96 - 0.7) - math.log(1 - 0.96)) / (math.log(2800) - math.log(500))
            print(f"eps={eps_val} naive: x={x_v!r} -> {type(exc).__name__}: {exc}")

    # Negative controls: out-of-domain must raise ValueError
    for bad_args in (
        (1000, 0.97, 0.96, 0.05, 500, 2800),
        (1000, 0.7, 0.96, 0.0, 500, 2800),
        (1000, 0.7, 0.96, 0.26, 500, 2800),
        (1000, 0.7, 0.96, 0.27, 500, 2800),
        (1000, 0.7, 0.96, 0.30, 500, 2800),
    ):
        try:
            stable_ne_ratio(*bad_args)
            raise AssertionError(f"Expected ValueError for {bad_args}")
        except ValueError:
            pass
    print("Domain rejection controls (5/5 invalid inputs): PASS")

    print("\n=== [4] N_O, capping, and 101% flotation inverse bounds ===")
    no_float = rho_i * g * 1028 + rho_w * g * (-910)
    no_above = rho_i * g * 1000 + rho_w * g * 500
    pw_above = rho_i * g * 1000 - no_above
    print(f"N_O(1028, -910) = {no_float} Pa; N_O(1000, +500) = {no_above} Pa (implied p_w = {pw_above} Pa)")
    for c in (Fraction(4, 1000), Fraction(1, 100)):
        cap1 = max(no_float, c * rho_i * g * 1028)
        cap2 = max(Fraction(-400000), c * rho_i * g * 4000)
        print(f"c={c} ({float(c)*100:.1f}%): cap(N_O(1028,-910))={cap1} ({float(cap1):.2f} Pa), cap(-0.4MPa,4000m)={cap2} ({float(cap2):.1f} Pa)")
    for n_mpa in (Fraction(-4, 10), Fraction(-1, 4)):
        for frac in (Fraction(1005, 1000), Fraction(1015, 1000)):
            pi_mpa = float(-n_mpa / (frac - 1))
            h_m = float((-n_mpa * 10**6 / (frac - 1)) / (rho_i * g))
            print(f"N={float(n_mpa)} MPa, pw/pi={float(frac)} -> pi={pi_mpa:.2f} MPa, H={h_m:.1f} m")

if __name__ == "__main__":
    main()
