"""Which cell volume does each energy/moment density in Kyvala et al. (2020),
Crystals 10, 430, Table 2 and Sections 2.2 and 3 imply?  Python 3.9+, stdlib only.

Printed per-cell quantities (meV per cell, mu_B per cell) and printed densities
(MJ/m^3, MA/m) are each taken as closed intervals of half a last digit.
"""
from math import sqrt

E_MEV = 1.602176634e-22      # J per meV (exact SI)
MU_B = 9.2740100783e-24      # J/T (CODATA 2018)
MU0 = 1.25663706212e-6       # N/A^2 (CODATA 2018)
A3 = 1e-30                   # m^3 per A^3

V_EXP = sqrt(3) / 2 * 4.968 ** 2 * 8.098   # Section 2.1 lattice constants
V_REL = 179.0                              # Section 2.2, relaxed alloy ("179 A^3")
V_UNR_TEXT = 173.0                         # Section 2.2, unrelaxed ("173 A^3")


def dens(per_cell, unit, V):
    """per-cell value -> density in M(unit)/m^3 for volume V (A^3)."""
    return per_cell * unit / (V * A3) / 1e6


def half(v, digits):
    h = 0.5 * 10 ** (-digits)
    return v - h, v + h


def vwin(per_cell, pdig, unit, printed, ddig):
    """Interval of volumes reproducing `printed` from `per_cell` (same sign)."""
    a_lo, a_hi = sorted(map(abs, half(per_cell, pdig)))
    b_lo, b_hi = sorted(map(abs, half(printed, ddig)))
    return a_lo * unit / (b_hi * 1e6 * A3), a_hi * unit / (b_lo * 1e6 * A3)


def check(name, per_cell, pdig, unit, printed, ddig, V):
    lo, hi = vwin(per_cell, pdig, unit, printed, ddig)
    d = dens(per_cell, unit, V)
    ok = lo <= V <= hi
    print(f"{name:34s} printed {printed:+.2f}  at V={V:6.2f}: {d:+.4f}  "
          f"V-window [{lo:6.2f}, {hi:6.2f}]  {'fits' if ok else 'FAILS'}")
    return ok, (lo, hi)


def main():
    print(f"V_exp = sqrt(3)/2 a^2 c = {V_EXP:.3f} A^3 (text: 173); relaxed 179 A^3")
    print("1 meV/A^3 =", round(E_MEV / A3 / 1e6, 4), "MJ/m^3;  1 mu_B/A^3 =",
          round(MU_B / A3 / 1e6, 4), "MA/m")

    print("\n== Table 2 against the stated volume of each row ==")
    rows = [("Fe2Hf K1 (-0.57 meV)", -0.57, 2, E_MEV, -0.54, 2, V_EXP),
            ("Fe2Hf Ms (13.48 muB)", 13.48, 2, MU_B, 0.72, 2, V_EXP),
            ("alloy unrelaxed K1 (0.88 meV)", 0.88, 2, E_MEV, 0.82, 2, V_EXP),
            ("alloy unrelaxed Ms (10.48 muB)", 10.48, 2, MU_B, 0.55, 2, V_EXP),
            ("alloy relaxed K1 (1.37 meV)", 1.37, 2, E_MEV, 1.27, 2, V_REL),
            ("alloy relaxed Ms (10.93 muB)", 10.93, 2, MU_B, 0.57, 2, V_REL)]
    res = {}
    for r in rows:
        res[r[0]] = check(*r)
    k_win = res["alloy relaxed K1 (1.37 meV)"][1]
    m_win = res["alloy relaxed Ms (10.93 muB)"][1]
    overlap = max(k_win[0], m_win[0]) <= min(k_win[1], m_win[1])
    print("relaxed row: one volume reproducing both K1 and Ms exists:", overlap)
    print(f"relaxed K1 if divided by 179: {dens(1.37, E_MEV, V_REL):.4f} MJ/m^3;"
          f" by V_exp: {dens(1.37, E_MEV, V_EXP):.4f}")
    print(f"relaxed Ms if divided by V_exp: {dens(10.93, MU_B, V_EXP):.4f} MA/m")
    need = [x * V_REL * A3 * 1e6 / E_MEV for x in half(1.27, 2)]
    print(f"MAE needed for 1.27 MJ/m^3 at 179 A^3: {need[0]:.4f}-{need[1]:.4f} meV (printed 1.37)")

    print("\n== anisotropy field ==")
    b_same = 2 * 1.37 * E_MEV / (10.93 * MU_B)
    b_mixed = 2 * dens(1.37, E_MEV, V_EXP) * 1e6 / (dens(10.93, MU_B, V_REL) * 1e6)
    b_table = 2 * 1.27 / 0.57
    for lab, b in (("same volume", b_same), ("K1@V_exp, Ms@179", b_mixed),
                   ("from Table 2 1.27/0.57", b_table)):
        print(f"{lab:24s} mu0 H_A = {b:.4f} T  H_A = {b / MU0 / 1e6:.4f} MA/m")
    print(f"4.5 T / mu0 = {4.5 / MU0 / 1e6:.4f} MA/m (printed 3.58)")
    lo = 2 * 1.365 * E_MEV / (10.935 * MU_B)
    hi = 2 * 1.375 * E_MEV / (10.925 * MU_B)
    print(f"same-volume mu0 H_A over the rounding box: [{lo:.4f}, {hi:.4f}] T -> 4.5 T reachable: {hi >= 4.45}")

    print("\n== further printed numbers ==")
    print(f"mu0 * 0.57 MA/m = {MU0 * 0.57e6:.4f} T (text: 0.72 T); mu0*[0.565,0.575] ="
          f" [{MU0 * 0.565e6:.4f}, {MU0 * 0.575e6:.4f}]")
    for V in (V_EXP, V_REL):
        print(f"Sec. 3, 0.13 meV (Sb-p SOC off) at V={V:.2f}: {dens(0.13, E_MEV, V):.4f} MJ/m^3")
    print("  window for 0.12:", [round(v, 1) for v in vwin(0.13, 2, E_MEV, 0.12, 2)])

    print("\n== controls ==")
    # positive: synthetic self-consistent row
    syn_k = round(dens(1.37, E_MEV, V_REL), 2)
    syn_m = round(dens(10.93, MU_B, V_REL), 2)
    ok1, w1 = check("synthetic K1 @179", 1.37, 2, E_MEV, syn_k, 2, V_REL)
    ok2, w2 = check("synthetic Ms @179", 10.93, 2, MU_B, syn_m, 2, V_REL)
    assert ok1 and ok2 and max(w1[0], w2[0]) <= min(w1[1], w2[1])
    # negative (a): replace printed 1.27 by 1.23 -> conflict disappears
    ok, _ = check("inject (a) K1 printed 1.23", 1.37, 2, E_MEV, 1.23, 2, V_REL)
    assert ok
    # negative (b): wrong magneton (x10) -> Ms fails
    ok, _ = check("inject (b) mu_B x10", 10.93, 2, MU_B * 10, 0.57, 2, V_REL)
    assert not ok
    # negative (c): swap volumes in relaxed row
    okk, _ = check("inject (c) K1 @179 swapped", 1.37, 2, E_MEV, 1.27, 2, V_REL)
    okm, _ = check("inject (c) Ms @V_exp swapped", 10.93, 2, MU_B, 0.57, 2, V_EXP)
    assert not okk and not okm
    print("controls passed")


if __name__ == "__main__":
    main()
