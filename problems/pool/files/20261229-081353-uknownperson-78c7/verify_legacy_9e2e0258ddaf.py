#!/usr/bin/env python3
"""Independent exact-Fraction verification script for OpenSciLang record legacy-9e2e0258ddaf
(audit of Iglesias Alvarez et al., 2023, Axioms, 12(4), 348, doi:10.3390/axioms12040348).

Uses Python standard library only (fractions.Fraction, math).
Never executes author scripts.
"""

from fractions import Fraction as F
import math


def main():
    # 1. Figure 9 confusion matrix (PDF p. 11)
    TN, FP, FN, TP = 149310, 463, 2475, 147752
    P, Q = TP + FN, TN + FP
    N, E = P + Q, FP + FN
    print(f"== 1. Fig. 9 counts & 11 metrics ==")
    print(f"P={P}, Q={Q}, N={N}, E={E}")
    acc = F(TP + TN, N)
    tpr, fpr = F(TP, P), F(FP, Q)
    tnr = F(TN, Q)
    ppv, npv = F(TP, TP + FP), F(TN, TN + FN)
    tss = tpr - fpr
    f1 = F(2 * TP, 2 * TP + FP + FN)
    bal = (tpr + tnr) / 2
    csi = F(TP, TP + FP + FN)
    mk = ppv + npv - 1
    pe = F(P * (TP + FP) + Q * (TN + FN), N * N)
    kappa = (acc - pe) / (1 - pe)
    mcc = (TP * TN - FP * FN) / math.sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    print(f"  Accuracy%  = {float(acc * 100):.10f}% ({acc * 100})")
    for lab, v in [("TSS", tss), ("TPR", tpr), ("TNR", tnr), ("PPV", ppv), ("NPV", npv),
                   ("F1", f1), ("BalAcc", bal), ("CSI", csi), ("Markedness", mk), ("Kappa", kappa)]:
        t2 = (v.numerator * 100 // v.denominator) / 100
        print(f"  {lab:10s} = {float(v):.10f} | round2={float(v):.2f} trunc2={t2:.2f}")
    print(f"  {'MCC':10s} = {mcc:.10f} | round2={mcc:.2f} trunc2={math.floor(mcc * 100) / 100:.2f}")

    # 2. Intermediate rounding of TPR - FPR
    print("\n== 2. Intermediate rounding of TPR - FPR ==")
    for dp in (2, 3):
        sc = 10 ** dp
        r_up = lambda x: F((x.numerator * sc * 2 + x.denominator) // (2 * x.denominator), sc)
        r_tr = lambda x: F((x.numerator * sc) // x.denominator, sc)
        r_ce = lambda x: F((x.numerator * sc + x.denominator - 1) // x.denominator, sc)
        print(f"  dp={dp}: half_up={float(r_up(tpr)-r_up(fpr)):.{dp}f} trunc={float(r_tr(tpr)-r_tr(fpr)):.{dp}f} trunc-ceil={float(r_tr(tpr)-r_ce(fpr)):.{dp}f}")

    # 3. Exhaustive brute-force allocation check on Fig. 9 class totals (132,030 allocations)
    print("\n== 3. Brute-force Fig. 9 error reallocations (E in 2911..2955) ==")
    n_alloc = 0
    min_all = F(2, 1)
    min_tr = F(2, 1)
    for e in range(2911, 2956):
        for x in range(e + 1):
            n_alloc += 1
            val = 1 - F(x, P) - F(e - x, Q)
            if val < min_all:
                min_all = val
            if e <= 2940 and val < min_tr:
                min_tr = val
    print(f"  allocations={n_alloc}, min_TSS_nearest={min_all} ({float(min_all):.10f}), min_TSS_truncate={min_tr} ({float(min_tr):.10f})")

    # 4. Exact minority-class upper bounds m_max at N=300,000 for (99.02%, 0.97)
    print("\n== 4. Minority-class feasibility bounds m_max (N=300000) ==")
    for rule, e_max, cap, strict in [
        ("nearest_closed", 2955, F(975, 1000), False),
        ("half_even",      2955, F(975, 1000), True),
        ("half_up",        2955, F(975, 1000), True),
        ("truncate",       2940, F(980, 1000), True),
    ]:
        q = F(e_max, 1 - cap)
        m_max = (q.numerator - 1) // q.denominator if (strict and q.denominator == 1) else q.numerator // q.denominator
        t_ok = 1 - F(e_max, m_max)
        t_no = 1 - F(e_max, m_max + 1)
        print(f"  {rule:14s}: E_max={e_max}, m_max={m_max} ({m_max/N*100:.4f}%), TSS(m_max)={float(t_ok):.10f}, TSS(m_max+1)={float(t_no):.10f}")
    print(f"  Fig. 9 minority Q={Q} exceeds truncate m_max=146999 by {Q - 146999} samples")

    # 5. Table 1 Kepler check & Fig. 5 transit phase width
    print("\n== 5. Table 1 Kepler & Fig. 5 phase width ==")
    DAY = 86400.0
    def a_over_r(p_d, m, r, gm_sun, r_sun):
        return ((gm_sun * m * (p_d * DAY) ** 2) / (4 * math.pi ** 2)) ** (1 / 3) / (r * r_sun)

    gm_iau, r_iau = 1.3271244e20, 6.957e8
    gm_cod = 6.67430e-11 * 1.98847e30
    ar_iau = a_over_r(9.12, 3.21, 1.00, gm_iau, r_iau)
    ar_cod = a_over_r(9.12, 3.21, 1.00, gm_cod, r_iau)
    ar_eq9 = a_over_r(9.12, 3.21, 3.21 ** 0.8, gm_iau, r_iau)
    ar_4pi = ar_iau * (math.pi ** (1 / 3))
    r1_lo = a_over_r(9.115, 3.205, 1.00, gm_iau, r_iau)
    r1_hi = a_over_r(9.125, 3.215, 1.00, gm_iau, r_iau)
    print(f"  R_eq9={3.21**0.8:.6f} | a/R*: IAU={ar_iau:.6f}, CODATA={ar_cod:.6f}, Eq9={ar_eq9:.6f}, lit_4pi={ar_4pi:.6f}")
    print(f"  fixed R*=1.00 rounding box: [{r1_lo:.4f}, {r1_hi:.4f}]")
    for lab, ar in [("Table1(27.09)", 27.09), ("IAU_R1", ar_iau), ("Eq9", ar_eq9), ("lit_4pi", ar_4pi)]:
        dp = math.asin(1.03 / ar) / math.pi
        print(f"  {lab:14s}: dPhase={dp:.5f} [{0.5-dp/2:.4f},{0.5+dp/2:.4f}], T14={9.12*dp*24:.3f} h, cad={9.12*dp*48:.2f}")
    print(f"  dPhase=0.012 -> a/R*={1.03/math.sin(math.pi*0.012):.2f}; [0.011, 0.013] -> [{1.03/math.sin(math.pi*0.013):.2f}, {1.03/math.sin(math.pi*0.011):.2f}]")
    print(f"  1060/60={1060/60:.4f} min, 30*1060/3600={30*1060/3600:.4f} h")

    # 6. Eqs. (7), (10), (11) counterexamples
    print("\n== 6. Eqs. (7), (10), (11) counterexamples ==")
    xs = [F(999, 1000), F(1999, 2000), F(1)]
    norm10 = [1 - (x - min(xs)) / (max(xs) - min(xs)) for x in xs]
    print(f"  Eq.(10) on [0.999,0.9995,1] -> {[str(v) for v in norm10]} (in [0,1], never negative)")
    p = 0.9
    print(f"  Eq.(11) y=1,p=0.9: printed={math.log(p)+2*math.log(1-p):.6f}, no_minus={math.log(p):.6f}, std={-math.log(p):.6f}")
    mu = F(4, 5)
    cs = [F(1, 10), F(2, 10), F(3, 10), F(4, 10)]
    i_prt = 1 - sum(c * (1 - mu) for c in cs)
    i_cl = 1 - sum(float(c) * (1 - float(mu) ** (m / 2)) for m, c in enumerate(cs, 1))
    print(f"  Eq.(7) r=3/5, mu=4/5: printed={i_prt} ({float(i_prt):.6f}), Claret={i_cl:.6f}")
    print("DONE")


if __name__ == "__main__":
    main()
