"""Independent mesh-current verification for legacy-af77ff534802 (Kirchhoff, 1845).

Uses a 3x3 exact symbolic mesh-current formulation (SymPy) rather than the
original nodal-potential formulation, and includes symbolic I5(w2), positive
controls, wrong-sign negative control, and physical failure cases.
"""

from __future__ import annotations

import math
import sympy as sp


def solve_mesh(w1, w2, w3, w4, w5, emf=sp.Integer(2), r_int=sp.Integer(1)):
    m1, m2, m3 = sp.symbols("m1 m2 m3")
    i1, i2, i3, i4, i5, ib = m1, -m2, -m1 + m3, m2 - m3, m1 - m2, m3
    eq1 = i1 * w1 + i5 * w5 - i3 * w3
    eq2 = -i2 * w2 + i4 * w4 - i5 * w5
    eq3 = ib * r_int + i3 * w3 - i4 * w4 - emf
    sol = sp.solve([eq1, eq2, eq3], [m1, m2, m3])
    return {
        1: sp.simplify(i1.subs(sol)),
        2: sp.simplify(i2.subs(sol)),
        3: sp.simplify(i3.subs(sol)),
        4: sp.simplify(i4.subs(sol)),
        5: sp.simplify(i5.subs(sol)),
        "b": sp.simplify(ib.subs(sol)),
    }


def main() -> None:
    print("== 1. Symbolic Bridge Solution ==")
    w2_sym = sp.symbols("w2")
    br_sym = solve_mesh(10, w2_sym, 15, 30, 5)
    print(f"  I5(w2) = {sp.factor(br_sym[5])}")
    print(f"  I5 = 0 iff w2 = {sp.solve(br_sym[5], w2_sym)}")

    print("== 2. Balanced (w2=20 Ohm) and Unbalanced (w2=21 Ohm) Cases ==")
    for w2_val in (20, 21):
        br = solve_mesh(10, w2_val, 15, 30, 5)
        w = {1: 10, 2: w2_val, 3: 15, 4: 30, 5: 5}
        kcl = (br[1] + br[2] - br[5], br[3] + br[4] + br[5], br["b"] - br[1] - br[3], br["b"] + br[2] + br[4])
        kvl1 = br[1] * w[1] + br[5] * w[5] - br[3] * w[3]
        kvl2 = br[2] * w[2] + br[5] * w[5] - br[4] * w[4]
        bat1 = br[1] * w[1] - br[2] * w[2] + br["b"]
        bat2 = br[3] * w[3] - br[4] * w[4] + br["b"]
        wrong_kvl2 = br[2] * w[2] - br[5] * w[5] - br[4] * w[4]
        va = 2 - br["b"]
        vc = va - br[1] * w[1]
        vd = va - br[3] * w[3]
        print(f"  w2={w2_val}: I=({br[1]}, {br[2]}, {br[3]}, {br[4]}, {br[5]}, Ib={br['b']}) A")
        print(f"    V=(VA={va}, VC={vc}, VD={vd}, VB=0) V")
        print(f"    KCL={kcl}, KVL=({kvl1}, {kvl2}), bat=({bat1}, {bat2}), wrong_KVL2={wrong_kvl2} V")
        if w2_val == 20:
            print(f"    A->B fixed: I_AC + I_CB = {br[1] - br[2]} A; drops AC={br[1]*w[1]} V, AD={br[3]*w[3]} V")

    print("== 3. Single Loop & Physical Failure Cases ==")
    print(f"  single_loop = {sp.Rational(10, 5)} A")
    r_val, c_val, emf, t_val = 1000.0, 1e-6, 10.0, 1e-3
    i_rc = (emf / r_val) * math.exp(-t_val / (r_val * c_val))
    i_disp = c_val * (emf / (r_val * c_val)) * math.exp(-t_val / (r_val * c_val))
    print(f"  RC t=1ms: i_cond={i_rc*1e3:.6f} mA, C*dV/dt={i_disp*1e3:.6f} mA")
    i_ind = -sp.Rational(1, 2) / 2
    print(f"  Faraday dPhi/dt=+0.5 Wb/s, R=2 Ohm: I={i_ind} A (|I|={abs(i_ind)} A)")


if __name__ == "__main__":
    main()
