"""Independent verification of Bose-Einstein occupation factor
for pool/20261226-070028-gavinnull-f97e (Benshalom et al., 2023).

Uses only Python standard library. No author code is imported or executed.
"""

from math import exp, expm1, pi

# SI 2019 exact defining constants
H = 6.62607015e-34       # J * s
C = 299792458.0          # m / s
KB = 1.380649e-23        # J / K
HBAR = H / (2.0 * pi)

# CODATA 2018 Hartree atomic unit conversions (used for Path C cross-check)
EH_PER_CM_INV = 1.0 / 219474.6313632   # E_h / cm^-1
EH_PER_K = 3.1668115634556e-6          # E_h / K


def check_case(sigma_cm, T_K, label):
    sigma_m = sigma_cm * 100.0
    Omega = 2.0 * pi * C * sigma_m

    # Path A: hbar * (2*pi*c*sigma) / (kB*T)
    x_A = HBAR * Omega / (KB * T_K)
    # Path B: second radiation constant c2 = hc/kB
    c2_cm_K = (H * C / KB) * 100.0
    x_B = c2_cm_K * sigma_cm / T_K
    # Path C: Hartree atomic units (hbar = 1)
    x_C = (sigma_cm * EH_PER_CM_INV) / (T_K * EH_PER_K)

    print(f"=== {label}: T = {T_K} K, sigma = {sigma_cm} cm^-1 ===")
    print(f"c2 = hc/kB = {c2_cm_K:.10f} cm*K")
    print(f"Path A (hbar*Omega/kBT)  = {x_A:.12f}")
    print(f"Path B (c2*sigma/T)      = {x_B:.12f}  rel_diff={abs(x_A-x_B)/x_A:.3e}")
    print(f"Path C (Hartree a.u.)    = {x_C:.12f}  rel_diff={abs(x_A-x_C)/x_A:.3e}")

    cases = [
        ("correct: hbar*2pi*c*sigma", x_A),
        ("drop 2pi: hbar*c*sigma",    x_A / (2.0 * pi)),
        ("extra 2pi: h*2pi*c*sigma",  x_A * (2.0 * pi)),
    ]
    n_ok = 1.0 / expm1(x_A)
    n_drop = 1.0 / expm1(x_A / (2.0 * pi))
    for name, x in cases:
        n = 1.0 / expm1(x)
        print(f"  {name:26s} x={x:.11f}  n={n:.8f}  n+1={n+1.0:.8f}  n/(n+1)={n/(n+1.0):.8f}  exp(-x)={exp(-x):.8f}")
    print(f"  Stokes factor ratio (drop 2pi / correct) = {(n_drop+1.0)/(n_ok+1.0):.6f}")

    n_ht = 1.0 / x_A - 0.5 + x_A / 12.0
    print(f"  High-T series (1/x - 1/2 + x/12) = {n_ht:.8f}, diff = {n_ht-n_ok:+.3e}, next term -x^3/720 = {-x_A**3/720:.3e}\n")


def main():
    check_case(100.0, 290.0, "Primary test case")
    check_case(45.0, 290.0, "Fig. 1c approximate peak (visual reference)")
    check_case(85.0, 290.0, "Fig. 1c approximate peak (visual reference)")


if __name__ == "__main__":
    main()
