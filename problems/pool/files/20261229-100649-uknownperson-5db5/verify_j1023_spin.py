"""Independent exact-arithmetic verification of J1023+0038 spin-frequency
comparisons in Baglio et al. (2025, ApJL 987 L19, doi:10.3847/2041-8213/add7d2)
and cross-check of Sarkar et al. (2026, arXiv:2601.01563v2, ApJ 1007, 2).

No author code is imported or executed.
"""
from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction as F
import math
import re

getcontext().prec = 50


def parse_paren_exact(text: str) -> tuple[F, F]:
    m = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)\(([0-9]+)\)", text)
    if not m:
        raise ValueError(f"Invalid parenthesized uncertainty: {text!r}")
    val_s, err_s = m.groups()
    frac_digits = len(val_s.partition(".")[2])
    return F(val_s), F(int(err_s), 10**frac_digits)


def frac_to_dec(x: F) -> Decimal:
    return Decimal(x.numerator) / Decimal(x.denominator)


def main() -> None:
    print("=== 1. Exact Parsing of Baglio et al. (2025) ApJL 987 L19 Values ===")
    nu_ixpe, s_ixpe = parse_paren_exact("592.42146705(9)")
    nu_j16, s_j16 = parse_paren_exact("592.421466890(3)")
    nu_b20, s_b20 = parse_paren_exact("592.421467042(7)")
    print(f"IXPE (§3.1, p.4):      nu = {nu_ixpe} Hz, sigma = {float(s_ixpe * 10**9):.1f} nHz")
    print(f"J16  (App. B, p.12):   nu = {nu_j16} Hz, sigma = {float(s_j16 * 10**9):.1f} nHz")
    print(f"B20  (App. B, p.12):   nu = {nu_b20} Hz, sigma = {float(s_b20 * 10**9):.1f} nHz")

    print("\n=== 2. Derived Quantities (Interface A) ===")
    P_s = F(1) / nu_ixpe
    P_ms_dec = frac_to_dec(P_s) * Decimal(1000)
    sigma_P_s = s_ixpe / (nu_ixpe**2)
    print(f"P = 1/nu_IXPE        = {str(P_ms_dec)[:26]} ms")
    print(f"sigma_P = s_nu/nu^2  = {float(sigma_P_s):.16e} s")

    # Synthetic sign check (not a paper value)
    nudot_syn = F(-2, 10**15)
    pdot_syn = -nudot_syn / (nu_ixpe**2)
    assert pdot_syn > 0
    print(f"Synthetic nudot=-2e-15 Hz/s -> Pdot = {float(pdot_syn):.16e} s/s (Pdot>0: {pdot_syn > 0})")

    # Observation window and orbital period conversions
    T_span = (F("60475.62") - F("60459.52")) * 86400
    P_orb_s = F("0.1980963155") * 86400
    print(f"IXPE total span T    = {float(T_span):.1f} s; 1/T = {float(F(1) / T_span * 10**9):.6f} nHz")
    print(f"sigma_IXPE * T       = {float(s_ixpe * T_span):.7f} cycles")
    print(f"P_orb                = {float(P_orb_s):.7f} s = {float(P_orb_s / 3600):.9f} hr")

    print("\n=== 3. Exact Rational Comparison (Interface B, k=3, Independent Errors) ===")
    for label, nu_p, s_p in (("J16", nu_j16, s_j16), ("B20", nu_b20, s_b20)):
        dnu = nu_ixpe - nu_p
        var = s_ixpe**2 + s_p**2
        dnu_nhz = dnu * 10**9
        var_nhz2 = var * 10**18
        sig_nhz = frac_to_dec(var_nhz2).sqrt()
        z = frac_to_dec(dnu_nhz) / sig_nhz
        ok_3s = (dnu**2 <= 9 * var)
        assert ok_3s
        # Correlation sensitivity bounds: rho in [-1, +1] -> sigma_eff in [|sm-sp|, sm+sp]
        sig_lo = abs(s_ixpe - s_p) * 10**9
        sig_hi = (s_ixpe + s_p) * 10**9
        z_hi = float(dnu_nhz / sig_lo)
        z_lo = float(dnu_nhz / sig_hi)
        print(f"{label}: dnu = {dnu} Hz = {float(dnu_nhz):.1f} nHz")
        print(f"     S^2 = {int(var_nhz2)} nHz^2, sigma = {str(sig_nhz)[:16]} nHz")
        print(f"     z = {str(z)[:14]}, dnu^2={int(dnu_nhz**2)} <= 9*S^2={int(9*var_nhz2)} -> {ok_3s}")
        print(f"     correlation range rho in [-1,+1]: sigma in [{int(sig_lo)}, {int(sig_hi)}] nHz, z in [{z_lo:.4f}, {z_hi:.4f}] (still <3)")

    print("\n=== 4. Negative Controls & Boundary Counterexample ===")
    # Boundary counterexample: nu_pred=1, s_pred=4, s_meas=3, k=3 -> S=5, 3*S=15
    nu_p_c, s_p_c, s_m_c, k_c = F(1), F(4), F(3), F(3)
    var_c = s_m_c**2 + s_p_c**2
    for offset, expected in ((-1, True), (0, True), (+1, False)):
        nu_m_c = F(16) + F(offset, 10**16)
        d_c = nu_m_c - nu_p_c
        exact_ok = (d_c**2 <= k_c**2 * var_c)
        float_z = (float(nu_m_c) - float(nu_p_c)) / math.sqrt(float(var_c))
        assert exact_ok is expected
        print(f"Boundary offset={offset:+d}e-16 Hz: exact_ok={exact_ok}, float_z={float_z:.17f}")

    # Sarkar et al. (2026) J1227-4853 naive cross-quantity checks (why Interface A/B must reject)
    r_gp = F(124, 3600)
    P_1227 = F("0.00169")
    nu_1227_naive = F(1) / P_1227
    print(f"Sarkar GP rate 124 hr^-1 -> naive 'nu' = {float(r_gp):.10f} Hz, 'P' = {float(F(1)/r_gp):.6f} s (invalid: event_rate)")
    print(f"Sarkar P=1.69 ms -> naive 1/P = {float(nu_1227_naive):.6f} Hz; naive dnu vs J1023 = {float(nu_ixpe - nu_1227_naive):.6f} Hz (invalid: different pulsar/epoch/timeref)")

    # Double-zero variance, negative sigma, non-positive k, zero nu
    def guard_compare(nu_m, s_m, nu_p, s_p, k, same_meta=True):
        if not same_meta or nu_m <= 0 or nu_p <= 0 or s_m < 0 or s_p < 0 or k <= 0:
            return "REJECT"
        s2 = s_m**2 + s_p**2
        if s2 == 0:
            return "REJECT_ZERO_VAR"
        return (nu_m - nu_p)**2 <= k**2 * s2

    assert guard_compare(F(1), F(0), F(1), F(0), F(3)) == "REJECT_ZERO_VAR"
    assert guard_compare(F(1), F(-1), F(1), F(1), F(3)) == "REJECT"
    assert guard_compare(F(1), F(1), F(1), F(1), F(0)) == "REJECT"
    assert guard_compare(F(0), F(1), F(1), F(1), F(3)) == "REJECT"
    assert guard_compare(nu_ixpe, s_ixpe, nu_j16, s_j16, F(3), same_meta=False) == "REJECT"
    print("Domain guards verified: zero-variance, negative sigma, k<=0, nu<=0, metadata mismatch all rejected")

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
