"""Independent verification for legacy-a643f79eb26a (Ohm local rule and sign).

Recomputes the exact two-segment Ohm circuit, copper wire scaling, open-circuit
gap limit, and tapered copper frustum integral (exact analytical expression and
1000-interval Simpson's rule) compared with four single-area approximations.
Standard library only; executes no author-supplied code.
"""
from __future__ import annotations

from fractions import Fraction as F
import math


def check(name: str, got, expected, passed: list[str]) -> None:
    if got != expected:
        raise AssertionError(f"{name}: got {got!r}, expected {expected!r}")
    passed.append(name)


def simpson(f, a: float, b: float, n: int = 1000) -> float:
    assert n % 2 == 0
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        total += (4 if i % 2 == 1 else 2) * f(a + i * h)
    return total * h / 3


def main() -> int:
    passed: list[str] = []

    # 1. Exact two-segment circuit: lambda0 = 1/2, lambda1 = 5/2, jump a = 3/2
    lam0, lam1, a1 = F(1, 2), F(5, 2), F(3, 2)
    A = a1
    L = lam0 + lam1
    S = A / L

    def u(y: F, O: F, c: F = F(0)) -> F:
        return (A / L) * y - O + c

    du0 = u(lam0, F(0)) - u(F(0), F(0))
    du1 = u(lam0 + lam1, F(0)) - u(lam0, F(0))
    closure = u(lam0 + lam1, a1) - u(F(0), F(0))

    check("A", A, F(3, 2), passed)
    check("L", L, F(3), passed)
    check("S", S, F(1, 2), passed)
    check("du0", du0, F(1, 4), passed)
    check("du0_eq_S_lam0", du0, S * lam0, passed)
    check("du0_eq_sec20", du0, A * lam0 / L, passed)
    check("du1", du1, F(5, 4), passed)
    check("du1_eq_S_lam1", du1, S * lam1, passed)
    check("du1_eq_sec20", du1, A * lam1 / L, passed)
    check("closure", closure, F(0), passed)
    check("ext_eq_A_minus_S_lam0", du1, A - S * lam0, passed)
    check("overest_frac", (A - du1) / du1, F(1, 5), passed)
    check("du_dx_positive", A / L > 0, True, passed)

    # 2. Copper wire scaling: l = 10 m, area = 1 mm^2 = 1e-6 m^2, rho = 1.68e-8 ohm*m
    rho = 1.68e-8
    lam_cu = rho * 10.0 / 1e-6
    check("cu_10m_1mm2", f"{lam_cu:.6f}", "0.168000", passed)

    # 3. Open-circuit gap limit
    expected_gaps = [
        (10.0, "0.1153846154", "1.153846154", "2.885e-01"),
        (1e3, "0.00149551346", "1.49551346", "3.739e-03"),
        (1e6, "1.4999955e-06", "1.4999955", "3.750e-06"),
        (1e9, "1.499999995e-09", "1.499999995", "3.750e-09"),
    ]
    for g, exp_s, exp_sg, exp_du in expected_gaps:
        s = 1.5 / (0.5 + 2.5 + g)
        print(f"gap {g:g}: S={s:.10g}, S*gap={s * g:.10g}, ext_du={s * 2.5:.3e}")
        check(f"gap_{g:g}_S", f"{s:.10g}", exp_s, passed)
        check(f"gap_{g:g}_Sgap", f"{s * g:.10g}", exp_sg, passed)
        check(f"gap_{g:g}_ext_du", f"{s * 2.5:.3e}", exp_du, passed)

    # 4. Tapered copper frustum: r1 = 0.5 mm, r2 = 1.5 mm, l = 1.0 m
    r1, r2, l = 0.5e-3, 1.5e-3, 1.0
    exact = rho * l / (math.pi * r1 * r2)
    num_simp = simpson(lambda x: rho / (math.pi * (r1 + (r2 - r1) * x / l) ** 2), 0.0, l, n=1000)
    assert abs(num_simp - exact) / exact < 1e-10
    passed.append("frustum_simpson_matches_exact")

    approx = {
        "ends_mean": rho * l / ((math.pi * r1 ** 2 + math.pi * r2 ** 2) / 2),
        "mid": rho * l / (math.pi * ((r1 + r2) / 2) ** 2),
        "len_mean_area": rho * l / (math.pi * (r1 ** 2 + r1 * r2 + r2 ** 2) / 3),
        "min_area": rho * l / (math.pi * r1 ** 2),
    }
    print(f"frustum exact={exact:.9e} ohm, simpson={num_simp:.9e} ohm")
    check("frustum_exact", f"{exact:.9e}", "7.130141451e-03", passed)
    for k, exp_v, exp_r in [
        ("ends_mean", "4.278084870e-03", "0.600000"),
        ("mid", "5.347606088e-03", "0.750000"),
        ("len_mean_area", "4.936251773e-03", "0.692308"),
        ("min_area", "2.139042435e-02", "3.000000"),
    ]:
        v = approx[k]
        print(f"  {k}: {v:.9e} ohm, ratio={v / exact:.6f}")
        check(f"frustum_{k}_val", f"{v:.9e}", exp_v, passed)
        check(f"frustum_{k}_ratio", f"{v / exact:.6f}", exp_r, passed)

    print(f"PASS: {len(passed)} independent checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
