#!/usr/bin/env python3
"""Independent verification for pool/legacy-f9c8b4e1cffe (Appl. Sci. 2024, 14, 1686).

Checks:
  [A] Exact SI/CODATA 2018-2022 conversions (Fraction & 50-digit mpmath).
  [B] Diagonal electronic numerator zero check at i=j, omega_0 > 0 (SymPy).
  [C] All synthetic examples, unit conversions, and rejection cases.
  [D] Fixed-point Rattle i64 bounds (self_energy_num, omega_sq_num) and w0=1,S=1 counterexample.
"""

from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 50

# Exact SI defining constants (2019 redefinition)
E_CHARGE = Fraction(1602176634, 10**28)   # C
H_PLANCK = Fraction(662607015, 10**42)    # J*s
C_LIGHT = Fraction(299792458)             # m/s

MEV_TO_CM1 = (Fraction(1, 1000) * E_CHARGE) / (H_PLANCK * C_LIGHT * 100)
CM1_TO_THZ = (C_LIGHT * 100) / Fraction(10**12)


def mpf_frac(f: Fraction) -> mp.mpf:
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def sigma_mev(m: Fraction, r: Fraction, epi: Fraction = Fraction(0), anh: Fraction = Fraction(0)) -> Fraction:
    if not (0 <= m <= 1):
        raise ValueError(f"m out of [0,1]: {m}")
    return epi + m * m * r - anh


def omega_sq(w0: Fraction, sig: Fraction, w0_unit: str, sig_unit: str, q: Fraction = Fraction(0)) -> Fraction:
    if q != 0:
        raise ValueError("q != 0 rejected")
    if w0_unit != "cm-1":
        raise ValueError(f"w0_unit {w0_unit} rejected")
    if sig_unit == "meV":
        s_cm1 = sig * MEV_TO_CM1
    elif sig_unit == "cm-1":
        s_cm1 = sig
    else:
        raise ValueError(f"sig_unit {sig_unit} rejected")
    if w0 <= 0:
        raise ValueError("w0 <= 0 rejected")
    w2 = w0 * w0 - 2 * w0 * s_cm1
    if w2 <= 0:
        raise ValueError(f"w2={float(w2):.3f} <= 0 rejected")
    return w2


def main() -> None:
    print("[A] Exact SI conversions")
    mev_cm1_f = mpf_frac(MEV_TO_CM1)
    cm1_thz_f = mpf_frac(CM1_TO_THZ)
    print(f"  1 meV = {mp.nstr(mev_cm1_f, 12)} cm^-1")
    print(f"  1 cm^-1 = {mp.nstr(cm1_thz_f, 12)} THz (ordinary nu)")
    assert mp.nstr(mev_cm1_f, 9) == "8.06554394"

    print("\n[B] Diagonal electronic numerator check (i=j, w0>0)")
    n_i, e_ik, w0_s = sp.symbols("n_i e_ik w0", positive=True)
    term = (n_i - n_i) / (e_ik - e_ik - w0_s)
    assert sp.simplify(term) == 0
    print(f"  symbolic (n_i - n_i)/(e_ik - e_ik - w0) = {sp.simplify(term)}")

    print("\n[C] Synthetic examples, rejections, and unit mismatches")
    cases = [
        ("harmonic", Fraction(445), Fraction(0), Fraction(0), Fraction(0), "cm-1", "meV", Fraction(0)),
        ("T>=TC m=0 R=-2.23 epi=0.5", Fraction(445), Fraction(0), Fraction(-223, 100), Fraction(1, 2), "cm-1", "meV", Fraction(0)),
        ("m=1 R=-2.23", Fraction(445), Fraction(1), Fraction(-223, 100), Fraction(0), "cm-1", "meV", Fraction(0)),
        ("m=1 R=-1.67", Fraction(445), Fraction(1), Fraction(-167, 100), Fraction(0), "cm-1", "meV", Fraction(0)),
        ("m=1 R=+2.23", Fraction(445), Fraction(1), Fraction(223, 100), Fraction(0), "cm-1", "meV", Fraction(0)),
        ("m=0.8 R=-2.23 epi=0.5", Fraction(445), Fraction(4, 5), Fraction(-223, 100), Fraction(1, 2), "cm-1", "meV", Fraction(0)),
        ("EuSe w0=153 m=1 R=+2.23", Fraction(153), Fraction(1), Fraction(223, 100), Fraction(0), "cm-1", "meV", Fraction(0)),
        ("meV mislabeled as cm-1", Fraction(445), Fraction(1), Fraction(-223, 100), Fraction(0), "cm-1", "cm-1", Fraction(0)),
    ]
    for name, w0, m, r, epi, wu, su, q in cases:
        s = sigma_mev(m, r, epi)
        w2 = omega_sq(w0, s, wu, su, q)
        w = mp.sqrt(mpf_frac(w2))
        print(f"  {name:<28}: w={mp.nstr(w, 9)} cm^-1")

    # Rejections
    rejs = 0
    for desc, fn in [
        ("M=3.5 as m", lambda: sigma_mev(Fraction(7, 2), Fraction(-223, 100))),
        ("bypass M^2*R on EuSe", lambda: omega_sq(Fraction(153), Fraction(49, 4) * Fraction(223, 100), "cm-1", "meV")),
        ("w0 in THz", lambda: omega_sq(Fraction(445) * CM1_TO_THZ, Fraction(0), "THz", "meV")),
        ("q != 0", lambda: omega_sq(Fraction(445), Fraction(0), "cm-1", "meV", q=Fraction(1, 10))),
        ("w0 = 0", lambda: omega_sq(Fraction(0), Fraction(0), "cm-1", "meV")),
        ("w0=1, Sigma=1 cm-1", lambda: omega_sq(Fraction(1), Fraction(1), "cm-1", "cm-1")),
    ]:
        try:
            fn()
            raise AssertionError(f"Should reject {desc}")
        except ValueError as exc:
            rejs += 1
            print(f"  REJECTED {desc}: {exc}")
    assert rejs == 6
    # Verify exact EuSe raw M^2*R w^2
    w2_raw = Fraction(153 * 153) - 2 * 153 * Fraction(49, 4) * Fraction(223, 100) * MEV_TO_CM1
    print(f"  EuSe raw M^2*R w^2 = {float(w2_raw):.3f} (cm^-1)^2")
    print(f"  w0=1, Sigma=1 cm^-1 -> w^2 = {1*1 - 2*1*1}")

    # Frequency conversions
    nu_445 = 445 * cm1_thz_f
    om_445 = 2 * mp.pi * nu_445
    wn_10thz = 10 / cm1_thz_f
    wn_10thz_ang = wn_10thz / (2 * mp.pi)
    wn_1thz = 1 / cm1_thz_f
    print(f"  445 cm^-1 -> nu={mp.nstr(nu_445, 7)} THz, omega={mp.nstr(om_445, 7)}e12 rad/s, ratio={mp.nstr(2*mp.pi, 7)}")
    print(f"  10 THz (nu) -> {mp.nstr(wn_10thz, 6)} cm^-1 (misread angular: {mp.nstr(wn_10thz_ang, 5)} cm^-1)")
    print(f"  1 THz (nu) -> {mp.nstr(wn_1thz, 6)} cm^-1 = {mp.nstr(wn_1thz/mev_cm1_f, 6)} meV")

    print("\n[D] Fixed-point Rattle i64 bounds")
    max_se = 3 * (1 << 31) * 10**6
    i64_max = (1 << 63) - 1
    max_w2 = 65535 * (10000 * 65535 + 2 * (1 << 31))
    print(f"  self_energy_num max abs = {max_se:.3e} <= i64_max ({i64_max:.3e}): {max_se <= i64_max}")
    print(f"  omega_sq_num max abs    = {max_w2:.3e} < 3.25e14: {max_w2 < 3.25e14}; <= i64_max: {max_w2 <= i64_max}")
    assert max_se <= i64_max and max_w2 < 3.25e14
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
