"""Van Vleck check of U(DOTA)(H2O) chi_x, chi_y (Tacconi et al., JACS 2026, 148, 1106).

Inputs taken from the paper: main text p. 1110 (|1> at 169 cm-1, <0|M|1> = 2.3 muB along x;
|2> at 427 cm-1, <0|M|2> = 1.7 muB along y); SI Table S6 (nine lowest SO-MS-CASPT2 levels);
SI Table S5 (chi principal values, 1e-8 m3/mol, 9 T; C = ab initio, F = fit).
Run: python vanvleck_check.py   (needs numpy only)
"""
import numpy as np

MU0, NA, MUB = 1.25663706212e-6, 6.02214076e23, 9.2740100783e-24  # SI, CODATA 2018
HC = 1.98644586e-23        # J per cm-1
KB = 0.695034800           # cm-1 per K
MUB_CM = 0.46686448        # cm-1 per T
UNIT = 1e-8                # m3/mol

LEVELS = np.array([0, 169, 427, 879, 1963, 1978, 2056, 2132, 2624], float)  # SI Table S6
TABLE = {  # T: (chi_xx C, F, chi_yy C, F), SI Table S5
    2: (19.60, 19.81, 4.01, 4.05),
    150: (13.46, 13.10, 3.45, 3.26),
    260: (8.82, 8.66, 3.05, 2.99),
}


def chi0(m, gap):
    """Ground-state two-singlet Van Vleck term 2 m^2 muB^2 / gap, molar SI, in 1e-8 m3/mol."""
    return MU0 * NA * 2 * m**2 * MUB**2 / (gap * HC) / UNIT


def pops(T):
    w = np.exp(-LEVELS / (KB * T))
    return w / w.sum()


def chi_pair(m, i, j, T):
    """Pair term 2 m^2 muB^2 (p_i - p_j)/(E_j - E_i), populations over all nine levels."""
    p = pops(T)
    return chi0(m, LEVELS[j] - LEVELS[i]) * (p[i] - p[j])


def chi_exact(m, gap, B, T):
    """Exact 2x2 diagonalisation at field B; chi = mu0 M / B (molar), M from free energy."""
    def free(b):
        h = np.array([[0.0, -m * MUB_CM * b], [-m * MUB_CM * b, gap]])
        e = np.linalg.eigvalsh(h)
        return -KB * T * np.log(np.exp(-(e - e.min()) / (KB * T)).sum()) + e.min()
    db = 1e-3
    M = -(free(B + db) - free(B - db)) / (2 * db) * HC  # cm-1/T * J/cm-1 = J/T per molecule
    return MU0 * NA * M / B / UNIT


print("Ground-state terms (T -> 0):")
for name, m, gap in (("x", 2.3, 169), ("y", 1.7, 427)):
    lo, hi = chi0(m - 0.05, gap + 0.5), chi0(m + 0.05, gap - 0.5)
    print(f"  chi_{name}: m={m} gap={gap}: {chi0(m, gap):.3f}  rounding range [{lo:.3f}, {hi:.3f}]")

print("\nRatio model/table (two-level pair term, nine-level populations):")
print("  T     chi_x   /C     /F     chi_y   /C     /F")
for T, (xc, xf, yc, yf) in TABLE.items():
    cx, cy = chi_pair(2.3, 0, 1, T), chi_pair(1.7, 0, 2, T)
    print(f"  {T:3d}  {cx:6.3f} {cx/xc:6.3f} {cx/xf:6.3f}   {cy:6.3f} {cy/yc:6.3f} {cy/yf:6.3f}")

print("\nMoment needed to reproduce the 2 K table value with the stated gap:")
for name, m, gap, vals in (("x", 2.3, 169, TABLE[2][:2]), ("y", 1.7, 427, TABLE[2][2:])):
    for lab, v in zip("CF", vals):
        print(f"  chi_{name} {lab}={v}: m = {m*np.sqrt(v/chi0(m, gap)):.4f} muB")

print("\nControl: exact diagonalisation at 9 T, 2 K vs linear term:")
for name, m, gap in (("x", 2.3, 169), ("y", 1.7, 427)):
    ex = chi_exact(m, gap, 9.0, 2.0)
    print(f"  chi_{name}: exact {ex:.4f}  linear {chi0(m, gap):.4f}  ratio {ex/chi0(m, gap):.5f}")

print("\nMoment needed if the 2 K table value is M/B at 9 T (exact 2x2 diagonalisation):")
for name, gap, vals in (("x", 169, TABLE[2][:2]), ("y", 427, TABLE[2][2:])):
    for lab, v in zip("CF", vals):
        lo, hi = 1.0, 3.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if chi_exact(mid, gap, 9.0, 2.0) < v else (lo, mid)
        print(f"  chi_{name} {lab}={v}: m = {lo:.4f} muB")

print("\nGap from chi_x(T)/chi_x(2 K) = tanh(gap/2kT), Table S5:")
for T in (150, 260):
    for k, lab in ((0, "C"), (1, "F")):
        r = TABLE[T][k] / TABLE[2][k]
        print(f"  T={T} {lab}: ratio {r:.4f} -> gap {2*KB*T*np.arctanh(r):.1f} cm-1")

print("\nPopulation of |1> (nine levels):",
      {T: round(float(pops(T)[1]), 4) for T in (50, 100, 150, 260)})

print("\nControl: N_A muB^2/k in emu K/mol (expect 0.37515):",
      round(NA * (9.2740100783e-21)**2 / 1.380649e-16, 5))
print("Control: Table S5 internal: chi_rh = xx-yy, chi_ax = zz-(xx+yy)/2 (C, 2 K):",
      round(19.60 - 4.01, 2), round(0.62 - (19.60 + 4.01) / 2, 3))
