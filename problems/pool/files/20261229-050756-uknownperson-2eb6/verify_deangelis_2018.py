"""Independent verification of De Angelis et al. (2018), Appl. Sci. 8(7), 1066.

Covers:
1. All 11 printed truncation-error constants in Sections 2.1-2.4 via exact
   periodic Fourier symbols (SymPy) and physical-space Taylor expansion.
2. Periodic equivalence of Eqs. (30)-(32) with Eqs. (1)+(7), (1)+(9), (1)+(11).
3. Table 2 (8 schemes x 5 columns = 40 entries) via root-finding (brentq) and
   adaptive quadrature (scipy.integrate.quad), plus admissible divisor [D_lo, D_hi].
4. 4SH-D1 phase-lead crossing & maximum relative overshoot, and 4SC-D0 amplitude
   attenuation at w = pi/2.
"""

import math
from sympy import Rational as R, I, sin, cos, symbols, series, simplify, lambdify, Function, Symbol
from scipy.optimize import brentq
from scipy.integrate import quad

w = symbols("w", real=True, positive=True)
h = Symbol("h", positive=True)
x = Symbol("x", real=True)


def s(m):
    return 2 * sin(m * w / 2) / m


def q(m):
    return 2 * (1 - cos(m * w)) / (m ** 2)


# Collocated Pade schemes: Eqs. (1), (13), (14)
P4 = sin(w) / (R(1, 3) * cos(w) + R(2, 3))
P6 = (R(14, 15) * sin(w) + R(1, 30) * sin(2 * w)) / (R(3, 5) + R(2, 5) * cos(w))
P8 = (
    R(25, 28) * sin(w) + R(2, 35) * sin(2 * w) - R(1, 420) * sin(3 * w)
) / (R(4, 7) + R(3, 7) * cos(w))

D1 = {
    "4CE-D1": R(4, 3) * sin(w) - sin(2 * w) / 6,
    "4CC-D1 (1)": P4,
    "6CC-D1 (13)": P6,
    "8CC-D1 (14)": P8,
    "4SC-D1 (2)": s(1) / (R(11, 12) + R(1, 12) * cos(w)),
    "4SE-D1 (3)": R(9, 8) * s(1) - R(1, 8) * s(3),
    "4SH-D1 (1)+(7)": R(3, 2) * s(1) - R(1, 2) * P4 * cos(w / 2),
    "6SC-D1 (17)": (R(63, 80) * s(1) + R(17, 80) * s(3)) / (R(62, 80) + R(18, 80) * cos(w)),
    "8SC-D1 (18)": (
        R(2675, 4032) * s(1) + R(925, 2688) * s(3) - R(61, 8064) * s(5)
    ) / (R(59, 84) + R(25, 84) * cos(w)),
    "6SH-D1 (13)+(15)": R(99, 64) * s(1) + R(1, 64) * s(3) - R(9, 16) * P6 * cos(w / 2),
    "8SH-D1 (14)+(16)": (
        R(25, 16) * s(1) + R(25, 1024) * s(3) - R(1, 1024) * s(5) - R(75, 128) * P8 * cos(w / 2)
    ),
}

D0 = {
    "6SH-D0 (8)+(1)": R(63, 64) * cos(w / 2) + R(1, 64) * cos(3 * w / 2) + R(9, 32) * P4 * sin(w / 2),
    "4SH-D0 (9)+(1)": cos(w / 2) + R(1, 4) * P4 * sin(w / 2),
    "4SC-D0 (10)": cos(w / 2) / (R(3, 4) + R(1, 4) * cos(w)),
}

D2 = {
    "4CH-D2 (11)+(1)": 2 * q(1) - P4 * sin(w),
    "4CC-D2 (12)": q(1) / (R(5, 6) + R(1, 6) * cos(w)),
}


def lead_coeff(name, n):
    """Return c in (numerical - exact) = c * h^(n-d) * f^(n) + ..."""
    for table, exact, factor in ((D1, w, I), (D0, 1, 1), (D2, w ** 2, -1)):
        if name in table:
            ser = series(table[name] - exact, w, 0, n + 3).removeO()
            for p in range(n):
                if ser.coeff(w, p) != 0:
                    raise RuntimeError(f"{name} nonzero coeff at w^{p}: {ser.coeff(w, p)}")
            return simplify(ser.coeff(w, n) * factor / (I ** n))
    raise KeyError(name)


def main():
    print("== 1. Eleven printed truncation-error constants (Fourier symbol, num - exact) ==")
    printed = [
        ("4CC-D1 (1)", 5, -R(1, 180)),
        ("4SC-D1 (2)", 5, -R(17, 5760)),
        ("4SE-D1 (3)", 5, R(9, 1920)),
        ("4SH-D1 (1)+(7)", 5, -R(13, 5760)),
        ("6SH-D0 (8)+(1)", 6, R(1, 1024)),
        ("4SH-D0 (9)+(1)", 4, R(1, 384)),
        ("4SC-D0 (10)", 4, R(1, 128)),
        ("4CH-D2 (11)+(1)", 6, R(1, 360)),
        ("4CC-D2 (12)", 6, R(1, 270)),
        ("6CC-D1 (13)", 7, R(1, 2100)),
        ("8CC-D1 (14)", 9, R(1, 17640)),
    ]
    abs_mismatch, sign_ok, sign_flip = [], [], []
    for name, n, c_pr in printed:
        c_got = lead_coeff(name, n)
        same_abs = abs(c_got) == abs(c_pr)
        same_sgn = (c_got * c_pr) > 0
        if not same_abs:
            abs_mismatch.append((name, c_pr, c_got))
        (sign_ok if same_sgn else sign_flip).append(name)
        print(
            f"  {name:16s} f^({n})  printed={str(c_pr):>9s}  computed={str(c_got):>9s}  "
            f"abs={'OK' if same_abs else 'MISMATCH'}  sign={'OK' if same_sgn else 'FLIP'}"
        )
    print(f"  Magnitude mismatches: {abs_mismatch}")
    print(f"  Sign matches (num-exact): {len(sign_ok)} -> {sign_ok}")
    print(f"  Sign flips   (num-exact): {len(sign_flip)} -> {sign_flip}")

    print("\n== 2. Independent physical-space Taylor expansion check ==")
    f = Function("f")
    f_p = series(f(x + h), h, 0, 8).removeO()
    f_m = series(f(x - h), h, 0, 8).removeO()
    eq12_lhs_f6 = R(1, 12) * 2 / math.factorial(4)
    eq12_rhs_f6 = R(2, math.factorial(6))
    print(f"  Eq. (12) f^(6): LHS={eq12_lhs_f6}, RHS={eq12_rhs_f6}, RHS-LHS={eq12_rhs_f6 - eq12_lhs_f6}")
    if eq12_rhs_f6 - eq12_lhs_f6 != -R(1, 240):
        raise RuntimeError("Eq. (12) physical-space check failed")

    eq3_num = R(9, 8) * (series(f(x + h / 2), h, 0, 7).removeO() - series(f(x - h / 2), h, 0, 7).removeO()) / h - (
        R(1, 8) * (series(f(x + 3 * h / 2), h, 0, 7).removeO() - series(f(x - 3 * h / 2), h, 0, 7).removeO()) / (3 * h)
    )
    print(f"  Eq. (3) num - exact: {simplify(eq3_num - f(x).diff(x))}")

    print("\n== 3. Periodic equivalence of Eqs. (30)-(32) ==")
    eq30 = (R(5, 8) * s(1) + R(3, 8) * s(3)) / (R(2, 3) + R(1, 3) * cos(w))
    eq31 = (R(23, 24) * cos(w / 2) + R(1, 24) * cos(3 * w / 2)) / (R(2, 3) + R(1, 3) * cos(w))
    eq32 = (R(2, 3) * q(1) + R(1, 3) * q(2)) / (R(2, 3) + R(1, 3) * cos(w))
    for lbl, e1, e2 in [
        ("Eq. (30) vs (1)+(7)", eq30, D1["4SH-D1 (1)+(7)"]),
        ("Eq. (31) vs (1)+(9)", eq31, D0["4SH-D0 (9)+(1)"]),
        ("Eq. (32) vs (1)+(11)", eq32, D2["4CH-D2 (11)+(1)"]),
    ]:
        diff = simplify(e1 - e2)
        if diff != 0:
            raise RuntimeError(f"{lbl} nonzero diff: {diff}")
        print(f"  {lbl}: diff = {diff}")

    print("\n== 4. Table 2 (8 schemes x 5 columns = 40 entries) via quad + brentq ==")
    table2 = {
        "4CE-D1": (0.444, 0.240, 0.133, 0.540, 0.135),
        "4CC-D1 (1)": (0.594, 0.355, 0.205, 0.668, 0.402),
        "4SC-D1 (2)": (0.782, 0.432, 0.243, 0.915, 0.965),
        "6SC-D1 (17)": (0.902, 0.612, 0.421, 0.954, 0.986),
        "8SC-D1 (18)": (0.950, 0.702, 0.530, 0.969, 0.993),
        "4SH-D1 (1)+(7)": (1.000, 0.468, 0.260, 0.977, 0.998),
        "6SH-D1 (13)+(15)": (1.000, 0.601, 0.405, 0.981, 0.998),
        "8SH-D1 (14)+(16)": (1.000, 0.678, 0.499, 0.985, 0.999),
    }

    D_lo, D_hi = 0.0, float("inf")
    D_cand = (math.pi ** 2) / 2.0
    mismatches = []
    for name, printed_row in table2.items():
        fn = lambdify(w, D1[name] - w, "math")
        ws = [0.05 + (math.pi - 0.05) * i / 4999 for i in range(5000)]
        vals = [abs(fn(wi)) / wi for wi in ws]

        e_vals = []
        for eps in (0.1, 0.01, 0.001):
            idx = next((i for i, v in enumerate(vals) if v > eps), None)
            if idx is None:
                e_vals.append(1.0)
            else:
                root = brentq(lambda t: abs(fn(t)) / t - eps, ws[max(0, idx - 1)], ws[idx], xtol=1e-12)
                e_vals.append(root / math.pi)

        raw1, _ = quad(lambda t: abs(fn(t)), 0.0, math.pi, epsabs=1e-11, epsrel=1e-11, limit=200)
        raw2, _ = quad(lambda t: (fn(t)) ** 2, 0.0, math.pi, epsabs=1e-11, epsrel=1e-11, limit=200)
        got_row = tuple(round(v, 3) for v in (*e_vals, 1.0 - raw1 / D_cand, 1.0 - raw2 / D_cand))
        if got_row != printed_row:
            mismatches.append((name, printed_row, got_row))

        for raw_val, c_pr in zip((raw1, raw2), printed_row[3:]):
            D_lo = max(D_lo, raw_val / (1.0005 - c_pr))
            D_hi = min(D_hi, raw_val / (0.9995 - c_pr))
        print(f"  {name:16s} got={got_row}  printed={printed_row}  raw=({raw1:.4f}, {raw2:.4f})")

    if mismatches:
        raise RuntimeError(f"Table 2 mismatches: {mismatches}")
    print(f"  Table 2 mismatches (40 entries): {mismatches}")
    print(f"  Admissible common divisor D: [{D_lo:.6f}, {D_hi:.6f}]  (pi^2/2 = {D_cand:.6f}, pi^3/3 = {math.pi**3/3:.6f})")

    fn_4ce = lambdify(w, D1["4CE-D1"] - w, "math")
    raw2_4ce, _ = quad(lambda t: (fn_4ce(t)) ** 2, 0.0, math.pi, epsabs=1e-11, epsrel=1e-11, limit=200)
    print(f"  4CE-D1 k=2 normalized by pi^3/3: {1 - raw2_4ce / (math.pi ** 3 / 3):.4f} (printed 0.135)")

    print("\n== 5. Phase-lead region of 4SH-D1 and 4SC-D0 amplitude attenuation ==")
    fn_4sh = lambdify(w, D1["4SH-D1 (1)+(7)"] - w, "math")
    w_zero = brentq(fn_4sh, 0.5 * math.pi, math.pi, xtol=1e-12)
    grid = [0.1 + (w_zero - 0.1) * i / 4000 for i in range(4001)]
    best_w = max(grid, key=lambda t: fn_4sh(t) / t)
    print(f"  4SH-D1 w' > w for w/pi < {w_zero / math.pi:.6f}")
    print(f"  4SH-D1 max (w'-w)/w = {fn_4sh(best_w) / best_w * 100:.4f}% at w/pi = {best_w / math.pi:.4f}")
    for cname in ("4CE-D1", "4CC-D1 (1)", "4SC-D1 (2)", "4SE-D1 (3)"):
        fc = lambdify(w, D1[cname] - w, "math")
        mx = max(fc(0.1 + (math.pi - 0.1) * i / 2000) for i in range(2001))
        print(f"  {cname:12s} max(w'-w) on [0.1, pi] = {mx:.6e} ({'lagging' if mx < 0 else 'LEADING'})")

    t_val = float(D0["4SC-D0 (10)"].subs(w, math.pi / 2))
    print(f"  4SC-D0 T(pi/2) = {t_val:.10f}  (T^2 = {t_val ** 2:.10f} vs 8/9 = {8 / 9:.10f})")


if __name__ == "__main__":
    main()
