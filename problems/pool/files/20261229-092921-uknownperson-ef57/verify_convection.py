"""Independent numerical and dimensional verification of Corcione et al. (2026)
Eqs. (1)-(14), (22), (25), (27), (32), (34), (A24)-(A29), (A33)-(A38)
and the claim in legacy-976043342f9f (standard library only)."""

from fractions import Fraction
import math

# Dimension vector order: (m, s, K, kg)
I64_MAX = 2**63 - 1
U64_MAX = 2**64 - 1

REQUIRED_DIMS = {
    "g": (1, -2, 0, 0),
    "beta": (0, 0, -1, 0),
    "dT": (0, 0, 1, 0),
    "x": (1, 0, 0, 0),
    "nu": (2, -1, 0, 0),
    "alpha": (2, -1, 0, 0),
}


class ContractError(ValueError):
    pass


def check_q_value(val):
    if not isinstance(val, Fraction):
        raise ContractError("Fraction required")
    if not (1 <= val.numerator <= I64_MAX and 1 <= val.denominator <= U64_MAX):
        raise ContractError(f"out of bounded Q range: {val.numerator}/{val.denominator}")


def parse_raw_q(num, den, dims):
    if type(num) is not int or type(den) is not int:
        raise ContractError("non-integer num/den")
    if not (1 <= num <= I64_MAX and 1 <= den <= U64_MAX):
        raise ContractError("num/den out of range")
    if len(dims) != 4 or any(type(d) is not int or not -128 <= d <= 127 for d in dims):
        raise ContractError("invalid dim vector")
    if math.gcd(num, den) != 1:
        raise ContractError("fraction not reduced")
    return Fraction(num, den), tuple(dims)


def mul_q(a, b):
    return a[0] * b[0], tuple(x + y for x, y in zip(a[1], b[1]))


def div_q(a, b):
    return a[0] / b[0], tuple(x - y for x, y in zip(a[1], b[1]))


def evaluate_groups(**inputs):
    for key, expected_dim in REQUIRED_DIMS.items():
        val, dim = inputs[key]
        if dim != expected_dim:
            raise ContractError(f"{key}: dim {dim} != {expected_dim}")
        if val <= 0:
            raise ContractError(f"{key}: must be > 0")
        check_q_value(val)
    b = mul_q(mul_q(inputs["g"], inputs["beta"]), inputs["dT"])
    check_q_value(b[0])
    uc2 = mul_q(b, inputs["x"])
    check_q_value(uc2[0])
    x3 = mul_q(mul_q(inputs["x"], inputs["x"]), inputs["x"])
    nu2 = mul_q(inputs["nu"], inputs["nu"])
    alpha2 = mul_q(inputs["alpha"], inputs["alpha"])
    alphanu = mul_q(inputs["alpha"], inputs["nu"])
    out = {
        "b": b,
        "Uc2": uc2,
        "Gr": div_q(mul_q(b, x3), nu2),
        "Pr": div_q(inputs["nu"], inputs["alpha"]),
        "Ra": div_q(mul_q(b, x3), alphanu),
        "Bo": div_q(mul_q(b, x3), alpha2),
    }
    for k in ("Gr", "Pr", "Ra", "Bo"):
        if out[k][1] != (0, 0, 0, 0):
            raise ContractError(f"{k} not dimensionless: {out[k][1]}")
        check_q_value(out[k][0])
    return out


def F_ede(pr):
    # Eq. (2): 0.6 * Pr^(1/2) / (1 + 2*Pr^(1/2) + 2*Pr)^(1/4)
    return 0.6 * math.sqrt(pr) / (1.0 + 2.0 * math.sqrt(pr) + 2.0 * pr) ** 0.25


def F_cu(pr):
    # Eq. (3): 0.503 * Pr^(1/4) / [1 + (0.492/Pr)^(9/16)]^(4/9)
    return 0.503 * (pr ** 0.25) / (1.0 + (0.492 / pr) ** (9.0 / 16.0)) ** (4.0 / 9.0)


def main():
    print("== 1. Exact dimensionless group special case ==")
    base = {
        "g": (Fraction(10, 1), (1, -2, 0, 0)),
        "beta": (Fraction(1, 300), (0, 0, -1, 0)),
        "dT": (Fraction(30, 1), (0, 0, 1, 0)),
        "x": (Fraction(1, 1), (1, 0, 0, 0)),
        "nu": (Fraction(1, 10000), (2, -1, 0, 0)),
        "alpha": (Fraction(1, 10000), (2, -1, 0, 0)),
    }
    res = evaluate_groups(**base)
    print(f"b={res['b'][0]} {res['b'][1]}, Uc2={res['Uc2'][0]} {res['Uc2'][1]}")
    print(f"Gr={res['Gr'][0]}, Pr={res['Pr'][0]}, Ra={res['Ra'][0]}, Bo={res['Bo'][0]}")
    assert res["Gr"][0] == res["Ra"][0] == res["Bo"][0] == 10**8
    assert res["Pr"][0] == 1
    assert res["Ra"][0] == res["Gr"][0] * res["Pr"][0]
    assert res["Bo"][0] == res["Gr"][0] * res["Pr"][0] ** 2
    assert Fraction(100, 1) ** 4 == res["Ra"][0]
    nu_ede_1 = F_ede(1.0) * (10**8) ** 0.25
    nu_cu_1 = F_cu(1.0) * (10**8) ** 0.25
    print(f"Nu_x(Pr=1, Ra=1e8): Ede={nu_ede_1:.12f}, CU={nu_cu_1:.12f}")

    print("\n== 2. Eq. (12) -> Eq. (13) check ==")
    for gb, tp, tinf, x in [
        (Fraction(1, 30), Fraction(330), Fraction(300), Fraction(1)),
        (Fraction(7, 3), Fraction(401, 2), Fraction(13), Fraction(3, 7)),
    ]:
        tav = (tp + tinf) / 2
        lhs = 2 * gb * (tav - tinf) * x
        rhs = gb * (tp - tinf) * x
        assert lhs == rhs
        print(f"lhs={lhs} == rhs={rhs}")
    # Negative control: wrong Tav = (2*Tp + Tinf)/3
    tav_bad = (2 * Fraction(330) + Fraction(300)) / 3
    assert 2 * Fraction(1, 30) * (tav_bad - 300) != Fraction(1)
    print("negative control (wrong Tav) detected mismatch: True")

    print("\n== 3. Appendix A/B exponent bookkeeping ==")
    # Eq. (A24) and (A33): delta_t^4 ~ x^2 / Uc^2, with Uc^2 ~ x => delta_t ~ x^(1/4)
    exp_dt = Fraction(2 - 1, 4)
    exp_ratio = exp_dt - 1
    assert exp_dt == Fraction(1, 4) and exp_ratio == Fraction(-3, 4)
    assert exp_ratio / 3 == Fraction(-1, 4)
    print(f"delta_t ~ x^{exp_dt}, delta_t/x ~ x^{exp_ratio} = Ra^{exp_ratio/3} = Bo^{exp_ratio/3}")
    for gm in (Fraction(1, 5), Fraction(1, 4), Fraction(1, 3), Fraction(2, 5)):
        p = 1 - 3 * gm
        print(f"gamma={gm}: delta_t ~ x^{p}, increasing={p > 0}, concave={0 < p < 1}")

    print("\n== 4. Asymptotes vs LeFevre Eqs. (4) & (8) ==")
    ede_inf_exact = 0.6 / (2.0 ** 0.25)
    cu_inf_exact = 0.503
    ede_0_exact = 0.6
    cu_0_exact = 0.503 / (0.492 ** 0.25)
    # Check numerically at Pr=1e12 and Pr=1e-12
    print(f"Pr->inf: Ede={F_ede(1e12)/(1e12**0.25):.6f} (exact {ede_inf_exact:.6f}), "
          f"CU={F_cu(1e12)/(1e12**0.25):.6f} (exact {cu_inf_exact:.6f}), LeFevre=0.5027")
    print(f"Pr->0:   Ede={F_ede(1e-12)/(1e-12**0.5):.6f} (exact {ede_0_exact:.6f}), "
          f"CU={F_cu(1e-12)/(1e-12**0.5):.6f} (exact {cu_0_exact:.6f}), LeFevre=0.6004")
    print(f"Relative diff vs LeFevre: Ede_inf={(ede_inf_exact-0.5027)/0.5027*100:+.3f}%, "
          f"CU_inf={(cu_inf_exact-0.5027)/0.5027*100:+.3f}%, "
          f"Ede_0={(ede_0_exact-0.6004)/0.6004*100:+.3f}%, "
          f"CU_0={(cu_0_exact-0.6004)/0.6004*100:+.3f}%")

    print("\n== 5. Table of f1(Pr), f2(Pr), Nu_CU/Nu_McAdams ==")
    prs = [0.001, 0.005, 0.01, 0.025, 0.1, 0.7, 1.0, 7.0, 100.0, 1000.0]
    table = {}
    for pr in prs:
        f1e, f1c = F_ede(pr) / pr**0.25, F_cu(pr) / pr**0.25
        f2e, f2c = F_ede(pr) / pr**0.5, F_cu(pr) / pr**0.5
        table[pr] = (f1e, f1c, f2e, f2c)
        print(f"Pr={pr:<7g} f1_Ede={f1e:.4f} f1_CU={f1c:.4f} f2_Ede={f2e:.4f} f2_CU={f2c:.4f} CU/McAdams={f1c/0.4425:.3f}")
    f1_hi = [table[p][1] for p in (0.7, 1.0, 7.0, 100.0, 1000.0)]
    f1_lo = [table[p][1] for p in (0.001, 0.005, 0.01, 0.025)]
    f2_lo = [table[p][3] for p in (0.001, 0.005, 0.01, 0.025)]
    print(f"spread f1_CU [0.7, 1000]: max/min = {max(f1_hi)/min(f1_hi):.4f}")
    print(f"spread f1_CU [0.001, 0.025]: max/min = {max(f1_lo)/min(f1_lo):.4f}")
    print(f"spread f2_CU [0.001, 0.025]: max/min = {max(f2_lo)/min(f2_lo):.4f}")

    print("\n== 6. Ra = 1e8 comparison (Pr=0.7 vs Pr=0.025) ==")
    ra = 1e8
    for pr in (0.7, 0.025):
        bo = ra * pr
        nu_cu_ra = (F_cu(pr) / pr**0.25) * ra**0.25
        nu_cu_bo = (F_cu(pr) / pr**0.5) * bo**0.25
        nu_ede_ra = (F_ede(pr) / pr**0.25) * ra**0.25
        nu_mc = 0.4425 * ra**0.25
        nu_sg = 0.565 * bo**0.25
        assert math.isclose(nu_cu_ra, nu_cu_bo, rel_tol=1e-12)
        print(f"Pr={pr}: Bo={bo:.6g}, Nu_CU(Ra)={nu_cu_ra:.6f}, Nu_CU(Bo)={nu_cu_bo:.6f}, "
              f"Nu_Ede={nu_ede_ra:.6f}, McAdams={nu_mc:.6f}, SG={nu_sg:.6f}, McAdams/Nu_CU={nu_mc/nu_cu_ra:.6f}")

    print("\n== 7. Negative & boundary controls for dims and Q encoding ==")
    bad_inputs = {
        "mu_as_nu": {"nu": (Fraction(18, 10**6), (-1, -1, 0, 1))},
        "k_as_alpha": {"alpha": (Fraction(26, 1000), (1, -3, -1, 1))},
        "beta_dT_as_beta": {"beta": (Fraction(1, 10), (0, 0, 0, 0))},
        "dT_negative": {"dT": (Fraction(-30), (0, 0, 1, 0))},
        "x_zero": {"x": (Fraction(0), (1, 0, 0, 0))},
        "beta_negative": {"beta": (Fraction(-1), (0, 0, -1, 0))},
        "beta_zero": {"beta": (Fraction(0), (0, 0, -1, 0))},
        "b_overflow_2e63": {
            "g": (Fraction(2**62), (1, -2, 0, 0)),
            "beta": (Fraction(2), (0, 0, -1, 0)),
            "dT": (Fraction(1), (0, 0, 1, 0)),
        },
        "x_overflow_2e21": {"x": (Fraction(2**21), (1, 0, 0, 0))},
        "alpha_den_overflow": {"alpha": (Fraction(1, 2**63), (2, -1, 0, 0))},
        "x_den_overflow": {"x": (Fraction(1, 2**24), (1, 0, 0, 0))},
    }
    for name, override in bad_inputs.items():
        args = dict(base)
        args.update(override)
        try:
            evaluate_groups(**args)
            raise AssertionError(f"should have rejected {name}")
        except ContractError as exc:
            print(f"REJECTED {name}: {exc}")

    for label, num, den in [
        ("den_zero", 1, 0),
        ("den_neg", 1, -1),
        ("den_2e64", 1, 2**64),
        ("unreduced_2_4", 2, 4),
        ("num_2e63", 2**63, 1),
    ]:
        try:
            parse_raw_q(num, den, (1, -2, 0, 0))
            raise AssertionError(f"should have rejected {label}")
        except ContractError as exc:
            print(f"REJECTED raw_q {label}: {exc}")

    ok_edge = parse_raw_q(2**63 - 1, 1, (1, -2, 0, 0))
    assert ok_edge[0] == 2**63 - 1
    print(f"ACCEPTED raw_q max_i64: {ok_edge[0]}")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
