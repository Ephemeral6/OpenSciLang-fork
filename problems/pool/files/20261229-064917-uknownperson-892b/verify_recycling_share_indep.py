"""Independent verification of legacy-a29dadb46b71 (Recycling 2025, 10(4), 122).

Single-threaded pure-stdlib exact-Fraction script checking:
  1. Steady-state closed loop share = 1 for SR in {0, 3%, 5%, 10%}
  2. C_Li cancellation invariance and closed-form equivalence
  3. Declining-production overshoot (101/11) and Rec=0.1 counterexample (101/110)
  4. Truncation N (L=25 > N=20 -> B_EoL=0) and 7 rejected invalid inputs
  5. Weibull survival vs failure interpretation (Sec. 3.4)
  6. Energies 2025, 18(3), 651 fine/coarse black-mass yield denominators
  7. Integer per-mille draft vs exact Fraction over 15,600 grid cases + exact
     upper bound 2,000,000 * (2^32 - 1) < 2^53
"""
from fractions import Fraction as Q
import math


class Reject(ValueError):
    pass


def b_eol(P, F_cdf, T, N):
    if type(N) is not int or N < 1:
        raise Reject("N < 1")
    total = Q(0)
    for i in range(1, N + 1):
        p = P[T - i]
        if p < 0:
            raise Reject("P < 0")
        cdf = [F_cdf(T - i, age) for age in range(N + 1)]
        if cdf[0] != 0 or not all(0 <= a <= b <= 1 for a, b in zip(cdf, cdf[1:])):
            raise Reject("invalid cohort CDF")
        total += p * (cdf[i] - cdf[i - 1])
    return total


def li_recycling(B, coll, P_T, SR, C_li, rec):
    for name, v in (("Coll", coll), ("Rec", rec), ("SR", SR)):
        if not (0 <= v <= 1):
            raise Reject(f"{name} outside [0,1]")
    if B < 0 or P_T < 0:
        raise Reject("negative flow")
    if C_li <= 0:
        raise Reject("C_Li <= 0")
    return (B * coll + P_T * SR) * C_li * rec


def share(B, coll, P_T, SR, C_li, rec):
    num = li_recycling(B, coll, P_T, SR, C_li, rec)
    if P_T <= 0:
        raise Reject("P_T <= 0")
    return num / (P_T * C_li * (1 + SR))


def int_share(B, P, coll, sr, rec):
    if not all(type(v) is int for v in (B, P, coll, sr, rec)):
        raise Reject("expected integers")
    if not (0 <= B < 2**32 and 0 < P < 2**32 and all(0 <= r <= 1000 for r in (coll, sr, rec))):
        raise Reject("integer input outside contract")
    return (B * coll + P * sr) * rec, 1000 * P * (1000 + sr)


def step_F(L):
    return lambda cohort, age: Q(1) if age >= L else Q(0)


def main():
    P = {y: Q(500) for y in range(1990, 2051)}
    print("== T1. Steady state (P=500, L=10<=20, Coll=Rec=1) ==")
    for sr in (Q(0), Q(3, 100), Q(5, 100), Q(10, 100)):
        B = b_eol(P, step_F(10), 2040, 20)
        s = share(B, Q(1), P[2040], sr, Q(1, 10), Q(1))
        assert B == Q(500) and s == Q(1)
        print(f"  SR={sr}: B_EoL={B}, share={s}")

    print("== T2 & T3. C_Li cancellation & closed form ==")
    vals = [share(Q(120), Q(9, 10), Q(1000), Q(1, 20), c, Q(1, 2)) for c in (Q(8, 100), Q(1, 10), Q(12, 100), Q(52, 100), Q(12, 10))]
    cf = Q(1, 2) * (Q(120) * Q(9, 10) / Q(1000) + Q(1, 20)) / (1 + Q(1, 20))
    assert len(set(vals)) == 1 and vals[0] == cf == Q(79, 1050)
    print(f"  5 C_Li values all equal {vals[0]} ({float(vals[0]):.6f}), matches closed form")

    print("== T4. Declining production overshoot & Rec<1 counterexample ==")
    P2 = {y: (Q(1000) if y < 2040 else Q(100)) for y in range(1990, 2051)}
    B2 = b_eol(P2, step_F(10), 2045, 20)
    s_rec1 = share(B2, Q(1), P2[2045], Q(1, 10), Q(1, 10), Q(1))
    s_rec01 = share(B2, Q(1), P2[2045], Q(1, 10), Q(1, 10), Q(1, 10))
    assert B2 == Q(1000) and s_rec1 == Q(101, 11) and s_rec01 == Q(101, 110)
    print(f"  B_EoL={B2}, P_T=100, Coll=1, SR=0.1 -> Rec=1: {s_rec1} ({float(s_rec1):.6f}) | Rec=0.1: {s_rec01} ({float(s_rec01):.6f})")

    print("== T5. Truncation N (L=25 > N=20) ==")
    b_trunc = b_eol(P, step_F(25), 2040, 20)
    assert b_trunc == 0
    print(f"  B_EoL={b_trunc}")

    print("== T6. Negative controls (7 invalid inputs) ==")
    for name, fn in [
        ("Coll=1.2", lambda: share(Q(1), Q(6, 5), Q(10), Q(1, 20), Q(1, 10), Q(1, 2))),
        ("Rec=-0.1", lambda: share(Q(1), Q(1), Q(10), Q(1, 20), Q(1, 10), Q(-1, 10))),
        ("P_T=0", lambda: share(Q(1), Q(1), Q(0), Q(1, 20), Q(1, 10), Q(1, 2))),
        ("C_Li=0", lambda: share(Q(1), Q(1), Q(10), Q(1, 20), Q(0), Q(1, 2))),
        ("SR=1.5", lambda: share(Q(1), Q(1), Q(10), Q(3, 2), Q(1, 10), Q(1, 2))),
        ("F non-monotone", lambda: b_eol(P, lambda c, t: Q(4, 5) if t == 8 else (Q(1, 2) if t == 9 else Q(0)), 2040, 20)),
        ("N=0", lambda: b_eol(P, step_F(10), 2040, 0)),
    ]:
        try:
            fn()
            raise AssertionError(name)
        except Reject as e:
            print(f"  [reject] {name}: {e}")

    print("== T7. Sec. 3.4 Weibull survival vs failure reading ==")
    for s8 in (0.80, 0.95):
        alpha = (math.log(-math.log(0.5)) - math.log(-math.log(s8))) / (math.log(10.0) - math.log(8.0))
        beta = 10.0 / (-math.log(0.5)) ** (1.0 / alpha)
        chk8 = math.exp(-(8.0 / beta) ** alpha)
        chk10 = math.exp(-(10.0 / beta) ** alpha)
        print(f"  S(8)={s8:.2f}: alpha={alpha:.4f}, beta={beta:.4f} yr | check S(8)={chk8:.6f}, S(10)={chk10:.6f}")
    print(f"  failure reading monotone (0.80<=0.50, 0.95<=0.50): {0.80<=0.50}, {0.95<=0.50}")

    print("== T8. Energies 2025, 18(3), 651 black-mass yield denominators ==")
    m_in = 50.0
    for mode, c_pct, f_g, c_tab, f_tab in [
        ("manual", 0.8936, 19.656, 44.6, 19.64),
        ("electric", 0.97, 26.082, 48.4, 26.08),
    ]:
        print(f"  {mode:8s}: fine/50g={f_g/m_in:.4f}, fine/coarse_pct={f_g/(m_in*c_pct):.4f}, fine/T2_g={f_g/c_tab:.4f}, T4/T2_g={f_tab/c_tab:.4f}")

    print("== T9. Integer per-mille draft (15,600 grid cases) & bit-width bound ==")
    n = agree = bad = 0
    for B in range(0, 13):
        for P_v in range(1, 13):
            for coll in (0, 1, 473, 900, 1000):
                for sr in (0, 30, 50, 100):
                    for rec in (0, 1, 500, 800, 1000):
                        num, den = int_share(B, P_v, coll, sr, rec)
                        q = share(Q(B), Q(coll, 1000), Q(P_v), Q(sr, 1000), Q(1, 10), Q(rec, 1000))
                        n += 1
                        if Q(num, den) == q:
                            agree += 1
                        if B * coll <= 1000 * P_v and num > den:
                            bad += 1
    assert n == 15600 and agree == 15600 and bad == 0
    max_num_den = 2_000_000 * (2**32 - 1)
    assert max_num_den < 2**53
    num_w, den_w = int_share(1000, 100, 1000, 100, 1000)
    assert num_w == 1_010_000_000 and den_w == 110_000_000 and Q(num_w, den_w) == Q(101, 11)
    print(f"  cases={n}, agree={agree}, bound_violations={bad}")
    print(f"  max_num=max_den={max_num_den} < 2^53={2**53}; witness num={num_w} > den={den_w}")


if __name__ == "__main__":
    main()
