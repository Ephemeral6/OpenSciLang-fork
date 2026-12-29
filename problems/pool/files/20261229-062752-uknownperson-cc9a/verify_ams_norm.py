"""Independent pure-stdlib verification of legacy-9a403026a657 (AMS tensor normalization).

Verifies all exact rational algebraic identities and synthetic test cases:
A. Permutation invariance of k'^2 and ordered U(k1 >= k2 >= k3, k1 > k3).
B. Translation invariance (full vs deviatoric tensor) for k'^2 and U.
C. Normalization to trace = 3 (scaling by 1/|k_mean|):
   - k'_norm = k'_raw / |k_mean| (strictly positive when k'_raw > 0).
   - Sign reversal of U under negative k_mean after re-sorting descending (dia example: 1 -> -1).
   - Undefined at zero mean; amplification by 1/|delta| for uniform shift delta.
D. Temperature ratio p'77 with per-temperature normalization:
   - p'_norm = p'_raw * |k_mean,RT / k_mean,77| (for non-zero means, k'_RT > 0).
   - Counterexample distinguishing delta-k ratio p77 (=1) vs k' ratio p'77 (=sqrt(4/3)).
E. Modern weak-field energy density reading (not in Biedermann 2018):
   - Volume vs mass susceptibility unit consistency at mu0*H = 1 T, rho = 3000 kg/m^3.
"""

from fractions import Fraction as F
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def kmean(k):
    return sum(k) / 3


def kprime_sq(k):
    m = kmean(k)
    return sum((x - m) ** 2 for x in k) / 3


def ordered(k):
    return sorted(k, reverse=True)


def U(k1, k2, k3):
    if not (k1 >= k2 >= k3) or k1 == k3:
        raise ValueError("ordered non-isotropic triple required")
    return (2 * k2 - k1 - k3) / (k1 - k3)


def normalize_trace3(k):
    s = sum(k)
    if s == 0:
        raise ValueError("zero mean")
    return [3 * x / s for x in k]


def deviatoric(k):
    m = kmean(k)
    return [x - m for x in k]


def p_sq(rt, lt):
    if kprime_sq(rt) == 0:
        raise ValueError("isotropic RT")
    return kprime_sq(lt) / kprime_sq(rt)


def expect_value_error(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise RuntimeError(f"Expected ValueError for {fn.__name__}{args}")


def main():
    e = F(1, 10**6)
    para = [F(500) * e, F(400) * e, F(300) * e]
    para2 = [F(500) * e, F(480) * e, F(300) * e]
    dia = [F(-12) * e, F(-12) * e, F(-13) * e]
    zero = [F(3) * e, F(-1) * e, F(-2) * e]

    # A. Permutation invariance (re-ordered) and rejection of unordered U call
    k1, k2, k3 = para2
    u_orig = U(k1, k2, k3)
    u_reord = U(*ordered([k3, k2, k1]))
    check(u_orig == u_reord == F(4, 5), "U ordered permutation invariance")
    check(kprime_sq([k1, k2, k3]) == kprime_sq([k3, k2, k1]), "k'^2 permutation invariance")
    expect_value_error(U, k3, k2, k1)
    # Note: algebraically evaluating (2*k2 - k3 - k1)/(k3 - k1) flips sign to -4/5 only because denominator flips
    check((2 * k2 - k3 - k1) / (k3 - k1) == -F(4, 5), "unordered formula gives -4/5")
    print(f"[CHECK A] U(ordered)={u_orig}; unordered formula=-4/5 (rejected by domain guard); k'^2 perm-invariant")

    # B. Full vs deviatoric (shift invariance)
    for name, k in (("para2", para2), ("dia", dia)):
        d = deviatoric(k)
        check(sum(d) == 0, f"{name} trace(dev)=0")
        check(kprime_sq(k) == kprime_sq(d), f"{name} k'^2 shift invariant")
        check(U(*ordered(k)) == U(*ordered(d)), f"{name} U shift invariant")
    print("[CHECK B] Full vs deviatoric: trace(dev)=0, k'^2 and ordered U strictly shift-invariant (para2, dia)")

    # C. Trace=3 normalization
    for name, k in (("para2", para2), ("dia", dia)):
        n = normalize_trace3(k)
        check(sum(n) == 3, f"{name} trace=3")
        m = kmean(k)
        check(kprime_sq(n) * m * m == kprime_sq(k), f"{name} k'^2 scales by 1/m^2")
        expected_sign = 1 if m > 0 else -1
        u_raw = U(*ordered(k))
        u_norm = U(*ordered(n))
        check(u_norm == u_raw * expected_sign, f"{name} U sign rule")
        max_raw = [i for i, x in enumerate(k) if x == max(k)]
        max_norm = [i for i, x in enumerate(n) if x == max(n)]
        print(
            f"[CHECK C] {name}: kmean={m} ({float(m):.6e}), norm={[str(x) for x in n]}, "
            f"k'_norm/k'_raw=1/|m|={float(1/abs(m)):.2f}, U raw={u_raw} -> norm={u_norm}, "
            f"max_idx raw={max_raw} -> norm={max_norm}"
        )
    check(kprime_sq(para2) == F(91, 11250000000) and kprime_sq(normalize_trace3(para2)) == F(91, 2048), "para2 k'^2 exact")
    check(kprime_sq(dia) == F(1, 4500000000000) and kprime_sq(normalize_trace3(dia)) == F(2, 1369), "dia k'^2 exact")

    # Zero-mean rejection & near-zero amplification
    expect_value_error(normalize_trace3, zero)
    expect_value_error(U, e, e, e)
    expect_value_error(p_sq, [e, e, e], para2)
    for delta in (e * e, -e * e):
        near = [x + delta for x in zero]
        nn = normalize_trace3(near)
        check(sum(nn) == 3, "near-zero trace=3")
        check(kprime_sq(nn) * delta * delta == kprime_sq(zero), "near-zero 1/delta^2 scaling")
    print("[CHECK C2] zero-mean/isotropic/RT=iso rejected; uniform shift +-1e-12 amplifies k' by 1e12")

    # D. p'77 per-temperature normalization & p77 vs p'77 counterexample
    rt = para
    lt = [F(2600) * e, F(1500) * e, F(400) * e]
    for label, cold in (("lt", lt), ("neg_lt", ordered([-x for x in lt])), ("iso", [e, e, e])):
        raw_sq = p_sq(rt, cold)
        norm_sq = p_sq(normalize_trace3(rt), normalize_trace3(cold))
        ratio_sq = abs(kmean(rt) / kmean(cold)) ** 2
        check(norm_sq == raw_sq * ratio_sq, f"{label} p'^2 scaling")
        if label != "iso":
            check(raw_sq == 121 and norm_sq == F(44, 15) ** 2 and abs(kmean(rt) / kmean(cold)) == F(4, 15), f"{label} exact values")
        else:
            check(raw_sq == 0 and norm_sq == 0, "iso zero")
    # Synthetic counterexample distinguishing p77 (delta-k ratio) from p'77 (k' ratio)
    rt_ce, lt_ce = [F(3), F(2), F(1)], [F(3), F(3), F(1)]
    p77_ce = (max(lt_ce) - min(lt_ce)) / (max(rt_ce) - min(rt_ce))
    pprime_sq_ce = p_sq(rt_ce, lt_ce)
    check(p77_ce == 1 and kprime_sq(rt_ce) == F(2, 3) and kprime_sq(lt_ce) == F(8, 9) and pprime_sq_ce == F(4, 3), "p77 vs p'77 counterexample")
    print(f"[CHECK D] p'77 raw=11, norm=44/15 ({float(F(44,15)):.6f}), |m_RT/m_77|=4/15; p77 vs p'77 counterexample: p77=1, (p'77)^2=4/3")

    # E. Modern weak-field energy density reading (NOT in Biedermann 2018)
    mu0 = 4 * math.pi * 1e-7
    mu0_h = 1.0
    h_field = mu0_h / mu0
    dw_13 = -0.5 * mu0 * float(para2[0] - para2[2]) * h_field * h_field
    dw_31 = -0.5 * mu0 * float(para2[2] - para2[0]) * h_field * h_field
    rho = 3000.0
    chi_mass = float(para2[0] - para2[2]) / rho
    dw_mass = -0.5 * mu0 * chi_mass * h_field * h_field
    check(abs(dw_13 + dw_31) < 1e-12 and abs(dw_mass * rho - dw_13) < 1e-10, "energy sign & unit check")
    n_p2 = normalize_trace3(para2)
    check(n_p2[0] - n_p2[2] == F(15, 32), "normalized diff 15/32")
    print(f"[CHECK E] modern reading (mu0H=1 T): dw(1-3)={dw_13:.6f} J/m^3, dw(3-1)={dw_31:.6f} J/m^3, mass={dw_mass:.6e} J/kg, norm diff={n_p2[0]-n_p2[2]}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
