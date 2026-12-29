"""Independent pure-stdlib verifier for pool/legacy-b224ee15004c
(Kondratyuk & Chouprik 2022, Nanomaterials 12, 4126 — Eq. 6 Merz inversion).

No local file paths, no third-party dependencies, no bare asserts.
Usage: python verify_merz_eq6.py
"""
from math import exp, log


def main():
    t_inf = 1.0e-10  # s (Table 1 row 2)
    alpha = 13.0e6   # V/cm (13 MV/cm)
    d_cm = 10.0e-7   # cm (10 nm)
    va = alpha * d_cm

    print(f"V_alpha = {va:.2f} V, t_inf = {t_inf*1e9:.1f} ns")
    for v_set, quoted_ns in ((-2.5, 20.0), (-5.0, 2.0)):
        t_signed = t_inf * exp(v_set / va) * 1e9
        t_abs = t_inf * exp(abs(v_set) / va) * 1e9
        t_merz = t_inf * exp(va / abs(v_set)) * 1e9
        va_signed = v_set / log(quoted_ns * 1e-9 / t_inf)
        va_merz = abs(v_set) * log(quoted_ns * 1e-9 / t_inf)
        print(
            f"V={v_set:+.1f} V: signed={t_signed:.4f} ns ({quoted_ns/t_signed:.1f}x shorter), "
            f"|V|={t_abs:.4f} ns, Merz={t_merz:.3f} ns, quoted={quoted_ns:.1f} ns | "
            f"va_signed={va_signed:.2f} V, va_merz={va_merz:.2f} V"
        )
    va_2pt = 5.0 * log(20.0 / 2.0)
    tinf_2pt = 20.0e-9 * exp(-va_2pt / 2.5) * 1e9
    print(f"two-anchor Merz fit: V_alpha={va_2pt:.2f} V, t_inf={tinf_2pt:.3f} ns")


if __name__ == "__main__":
    main()
