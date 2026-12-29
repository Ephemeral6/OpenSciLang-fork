"""Independent symbolic and exact-rational verification of conformal BDNK large-k criteria.

Checks Hoult & Kovtun (2020), arXiv:2004.04102v2 / JHEP06(2020)067:
- eq. (2.7): conformal relations epsilon=d*p, eps_i=d*pi_i, pi_1=d*pi_2, nu_1=d*nu_2
- eq. (3.10): shear channel stability & causality theta_1 > eta > 0
- eq. (3.14), (3.16), (3.17): large-k sound quadratic factor ax^2+bx+c=0, roots in (0,1)
- eq. (3.25): reduced conformal inequalities for pi_3=theta_3=nu_1=gamma_1=0
- Also checks the Rattle draft predicate, positive/reject/boundary examples,
  200,000 independent exact rational samples, boundary samples, and negative controls.

No author code is executed; all expressions are built directly from the paper equations.
"""

from fractions import Fraction as F
import math
import random
import sympy as sp


def quadratic_coeffs(d, eta, theta1, pi2):
    """Build (a, b, c) from eq. (3.17) using conformal relations (2.7) and eps_3=pi_3=theta_3=0."""
    pi1 = d * pi2
    eps1 = d * pi1
    eps2 = d * pi2
    g = F(2 * d - 2, d) * eta
    a = eps1 * theta1
    b = -theta1 * pi1 - eps2 * (theta1 + pi1) - eps1 * (g - pi2)
    c = theta1 * (pi2 - g)
    return a, b, c


def cond_316(a, b, c):
    """eq. (3.16): necessary and sufficient condition for two distinct real roots in (0, 1) when a > 0."""
    return a > 0 and (b * b - 4 * a * c) > 0 and b < 0 and 0 < c < a and (a + b + c) > 0


def cond_325(d, eta, theta1, pi2):
    """eq. (3.25): reduced conformal large-k inequalities."""
    lhs1 = pi2 > F(2 * d - 2, d) * eta
    lhs2 = 1 - F(2 * d, d - 1) * eta / theta1 - F(2, d * (d - 1)) * eta / pi2 > 0
    return lhs1 and lhs2


def shear_310(eta, theta1):
    """eq. (3.10): shear channel stability and causality."""
    return theta1 > eta > 0


def rattle_pred(d, eta, theta1, pi2):
    """Cleared-denominator predicate from the original record's Rattle draft."""
    return (
        theta1 > eta
        and d * pi2 > (2 * d - 2) * eta
        and d * (d - 1) * pi2 * theta1 > 2 * d * d * eta * pi2 + 2 * eta * theta1
    )


def real_space_det_check():
    """Verify eq. (3.14) against the real-space characteristic polynomial in Sec. 4."""
    d, eta, th, p2, s2 = sp.symbols("d eta theta1 pi2 s2", positive=True)
    # In local rest frame u=(1,0,...,0), xi=(xi_0, k), s2 = (u.xi)^2 / (xi.Delta.xi) = c_s^2
    # Paper Sec. 4 (with theta_2 = theta_1):
    # theta_2((2d-2)/d*eta - pi_2) - [...] s2 - eps_1*theta_1 s2^2 = 0
    pi1 = d * p2
    eps1 = d * pi1
    eps2 = d * p2
    g = sp.Rational(2, 1) * (d - 1) / d * eta
    eq314 = eps1 * th * s2**2 - s2 * (th * pi1 + eps2 * (th + pi1) + eps1 * (g - p2)) - th * (g - p2)
    eq_sec4 = -(th * (g - p2) + (eps1 * (g - p2) + eps2 * (th + pi1) + th * pi1) * s2 - eps1 * th * s2**2)
    return sp.simplify(eq314 - eq_sec4)


def symbolic_proof():
    """Exact symbolic proof of (3.16) & (3.10) <=> (3.25) for d >= 2, eta, theta1, pi2 > 0."""
    d, eta, th, p2 = sp.symbols("d eta theta1 pi2", positive=True)
    g = 2 * (d - 1) / d * eta
    pi1 = d * p2
    eps1 = d * pi1
    eps2 = d * p2
    a = eps1 * th
    b = -th * pi1 - eps2 * (th + pi1) - eps1 * (g - p2)
    c = th * (p2 - g)

    # 1. Exact closed forms
    diff_a = sp.simplify(a - d**2 * p2 * th)
    diff_b = sp.simplify(b - (-2 * d * p2 * th - d**2 * p2 * g))
    diff_c = sp.simplify(c - th * (p2 - g))

    # 2. a - c > 0 identity
    a_minus_c = sp.expand(a - c)
    a_minus_c_target = sp.expand((d**2 - 1) * p2 * th + th * g)
    diff_ac = sp.simplify(a_minus_c - a_minus_c_target)

    # 3. Discriminant identity: b^2 - 4ac > 0 manifestly for d >= 2, eta, th, p2 > 0
    disc = sp.expand(b**2 - 4 * a * c)
    disc_target = sp.expand(4 * d**3 * p2**2 * th * g + d**4 * p2**2 * g**2 + 4 * d**2 * p2 * th**2 * g)
    diff_disc = sp.simplify(disc - disc_target)

    # 4. a + b + c identity vs (3.25b)
    lhs_325b = 1 - 2 * d / (d - 1) * eta / th - 2 / (d * (d - 1)) * eta / p2
    diff_sum = sp.simplify((a + b + c) - (d - 1) ** 2 * p2 * th * lhs_325b)

    # 5. Cleared-denominator equivalence for Rattle draft
    rattle_rhs = d * (d - 1) * p2 * th - (2 * d**2 * eta * p2 + 2 * eta * th)
    diff_rattle = sp.simplify(rattle_rhs - d * (d - 1) * p2 * th * lhs_325b)

    # 6. Show (3.25b) implies (3.10) automatically:
    # From lhs_325b > 0 and eta, p2 > 0: 1 > 2d/(d-1) * eta/th  =>  th > 2d/(d-1) * eta > 2*eta > eta.
    # Also check d=3 sufficient condition: 1 - 3*eta/th - eta/(3*p2) > 1 - 3/4 - 1/4 = 0.
    lhs_325b_d3 = sp.simplify(lhs_325b.subs(d, 3))

    return {
        "real_space_diff": real_space_det_check(),
        "diff_a": diff_a,
        "diff_b": diff_b,
        "diff_c": diff_c,
        "diff_a_minus_c": diff_ac,
        "diff_disc": diff_disc,
        "diff_sum_vs_325b": diff_sum,
        "diff_rattle_vs_325b": diff_rattle,
        "disc_factored": str(sp.factor(disc)),
        "lhs_325b_d3": str(lhs_325b_d3),
    }


def main():
    print("== 1. Symbolic proofs (SymPy) ==")
    res = symbolic_proof()
    for k, v in res.items():
        print(f"  {k}: {v}")
    assert all(
        res[k] == 0
        for k in [
            "real_space_diff",
            "diff_a",
            "diff_b",
            "diff_c",
            "diff_a_minus_c",
            "diff_disc",
            "diff_sum_vs_325b",
            "diff_rattle_vs_325b",
        ]
    )

    print("\n== 2. Paper / record numerical examples ==")
    # Positive example: d=3, eta=1, theta1=5, pi2=2
    a, b, c = quadratic_coeffs(3, F(1), F(5), F(2))
    disc = b * b - 4 * a * c
    r1 = (-float(b) - math.sqrt(float(disc))) / (2 * float(a))
    r2 = (-float(b) + math.sqrt(float(disc))) / (2 * float(a))
    print(f"  pos (3,1,5,2): a={a}, b={b}, c={c}, disc={disc}")
    print(f"    c_s^2 = ({r1:.12f}, {r2:.12f}), c_s = ({math.sqrt(r1):.10f}, {math.sqrt(r2):.10f})")
    print(
        f"    (3.16)={cond_316(a,b,c)}, (3.25)={cond_325(3,F(1),F(5),F(2))}, "
        f"(3.10)={shear_310(F(1),F(5))}, rattle={rattle_pred(3,F(1),F(5),F(2))}"
    )

    # Check roots plug back into quadratic accurately
    for x in (r1, r2):
        resid = float(a) * x * x + float(b) * x + float(c)
        assert abs(resid) < 1e-13
        assert 0.0 < x < 1.0

    # Reject and boundary examples
    cases = [
        ("reject_325b", 3, F(1), F(2), F(2)),
        ("reject_325a", 3, F(1), F(5), F(1)),
        ("reject_310_and_325b", 3, F(1), F(1, 2), F(10)),
        ("boundary_325a_d3", 3, F(1), F(4), F(4, 3)),
        ("boundary_325b_exact", 3, F(1), F(6), F(2, 3)),  # c<0 so also violates 325a
        ("boundary_325b_only", 3, F(1), F(16, 5), F(16, 3)),  # 1 - 15/16 - 1/16 = 0, p2 > 4/3
    ]
    for name, d, e, t, p in cases:
        A, B, C = quadratic_coeffs(d, e, t, p)
        print(
            f"  {name} ({d},{e},{t},{p}): a={A}, b={B}, c={C}, a+b+c={A+B+C}, "
            f"(3.16)={cond_316(A,B,C)}, (3.25)={cond_325(d,e,t,p)}, "
            f"(3.10)={shear_310(e,t)}, rattle={rattle_pred(d,e,t,p)}"
        )

    print("\n== 3. Independent exact rational sampling (200,000 samples, d in {2..6}) ==")
    rng = random.Random(140045)
    n_samples = 200000
    n_admit = 0
    mism_316_325 = 0
    mism_rattle = 0
    d3_suff_checked = 0
    d3_suff_fail = 0
    for _ in range(n_samples):
        d = rng.choice([2, 3, 4, 5, 6])
        e = F(rng.randint(1, 60), rng.randint(1, 25))
        t = F(rng.randint(1, 500), rng.randint(1, 25))
        p = F(rng.randint(1, 500), rng.randint(1, 25))
        A, B, C = quadratic_coeffs(d, e, t, p)
        c316 = cond_316(A, B, C)
        c325 = cond_325(d, e, t, p)
        s310 = shear_310(e, t)
        rat = rattle_pred(d, e, t, p)
        if c316:
            n_admit += 1
        if c316 != c325:
            mism_316_325 += 1
        if (c316 and s310) != rat:
            mism_rattle += 1
        if d == 3 and p > F(4, 3) * e and t > 4 * e:
            d3_suff_checked += 1
            if not c316:
                d3_suff_fail += 1
    print(f"  samples={n_samples}, admitted={n_admit}, mism_316_325={mism_316_325}, mism_rattle={mism_rattle}")
    print(f"  d3_suff_checked={d3_suff_checked}, d3_suff_fail={d3_suff_fail}")

    print("\n== 4. Boundary exact rational sampling (10,000 samples on c=0 or a+b+c=0) ==")
    b_pass_316 = 0
    b_pass_325 = 0
    n_b = 10000
    for i in range(n_b):
        d = rng.choice([2, 3, 4, 5, 6])
        e = F(rng.randint(1, 40), rng.randint(1, 20))
        if i % 2 == 0:
            # On c = 0 boundary: pi2 = (2d-2)/d * eta
            p = F(2 * d - 2, d) * e
            t = F(rng.randint(1, 300), rng.randint(1, 20))
        else:
            # On a+b+c = 0 boundary: 2d/(d-1) * e/t + 2/(d(d-1)) * e/p = 1
            p = F(2 * d - 2, d) * e + F(rng.randint(1, 100), rng.randint(1, 20))
            rem = 1 - F(2, d * (d - 1)) * e / p
            if rem <= 0:
                p = F(10, 1) * e
                rem = 1 - F(2, d * (d - 1)) * e / p
            t = F(2 * d, d - 1) * e / rem
        A, B, C = quadratic_coeffs(d, e, t, p)
        if cond_316(A, B, C):
            b_pass_316 += 1
        if cond_325(d, e, t, p):
            b_pass_325 += 1
    print(f"  boundary_samples={n_b}, passed_316={b_pass_316}, passed_325={b_pass_325}")

    print("\n== 5. Negative controls (domain violations & wrong coefficient) ==")
    # Control A: wrong sign in b -> breaks equivalence
    bad_b_mism = 0
    for _ in range(500):
        d, e, t, p = 3, F(1), F(rng.randint(5, 20), 2), F(rng.randint(3, 20), 2)
        A, B, C = quadratic_coeffs(d, e, t, p)
        if cond_316(A, -B, C) != cond_325(d, e, t, p):
            bad_b_mism += 1
    print(f"  control_wrong_sign_b mismatches: {bad_b_mism} / 500")

    # Control B: eta = 0 makes disc = 0 -> (3.16) fails while (3.25) gives True
    A0, B0, C0 = quadratic_coeffs(3, F(0), F(5), F(2))
    print(
        f"  control_eta_zero (3,0,5,2): a={A0}, b={B0}, c={C0}, disc={B0*B0-4*A0*C0}, "
        f"(3.16)={cond_316(A0,B0,C0)}, (3.25)={cond_325(3,F(0),F(5),F(2))}"
    )

    # Control C: theta1 = 0 (Landau-Lifshitz) -> a=0, violates a>0
    AL, BL, CL = quadratic_coeffs(3, F(1), F(0), F(2))
    print(f"  control_theta1_zero (3,1,0,2): a={AL}, b={BL}, c={CL}, (3.16)={cond_316(AL,BL,CL)}")

    # Control D: negative pi2 allowed? Wait: if eta=1, theta1=5, pi2=-1, c<0 and 3.25a fails.
    # Paper Sec 3 says causality alone allows negative pi2; check with theta1=-1, pi2=-1 -> a>0!
    AN, BN, CN = quadratic_coeffs(3, F(1), F(-1), F(-1))
    print(
        f"  control_both_neg (3,1,-1,-1): a={AN}, b={BN}, c={CN}, a+b+c={AN+BN+CN}, "
        f"(3.16)={cond_316(AN,BN,CN)}, (3.25)={cond_325(3,F(1),F(-1),F(-1))}, (3.10)={shear_310(F(1),F(-1))}"
    )


if __name__ == "__main__":
    main()
