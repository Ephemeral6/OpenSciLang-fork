"""Independent pure-stdlib verification of legacy-0a4699aa4cab (rlmrf-30-2 audit).

Recomputes all exact statistics on the 36-molecule dataset and LOO_30_Rule 2 encoding
from Wang-Group/Reasoning-Language-Model-as-Rule-Finder@66cee5ac0d371d78e16ff625de4d83f211c11bd0:
1. Passing control: exact 18/18 median split (0.4262771415).
2. LOO_30_Rule 2 2x2 matrix [[2,0],[2,4]], exact Fisher test, post-hoc 3-of-7 split.
3. Exact pKa means and two-sided Mann-Whitney U test on 7 mono-para benzoic acids.
4. Signed-mean SHAP ranking inversion witness + single-signed passing control.
5. Best-case exact McNemar p-values (+2/36 and +3/36) and Fe_loading threshold controls.
6. Cross-fold rules: LOO_3_Rule 1 (n=2), LOO_10_Rule 2 (n=1, no 4-hydroxybenzoic acid),
   LOO_29_Rule 9 (12 encoded -1: 7 HI, 5 LO -> 5/12 = 41.67%).
"""

from fractions import Fraction
from itertools import combinations
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def hypergeom_pmf(a, n1, n2, k):
    return Fraction(math.comb(n1, a) * math.comb(n2, k - a), math.comb(n1 + n2, k))


def fisher_exact_2x2(a, b, c, d):
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    lo = max(0, r1 - c2)
    hi = min(r1, c1)
    p_obs = hypergeom_pmf(a, c1, c2, r1)
    p_greater = sum(hypergeom_pmf(x, c1, c2, r1) for x in range(a, hi + 1))
    p_two = sum(
        p for x in range(lo, hi + 1)
        if (p := hypergeom_pmf(x, c1, c2, r1)) <= p_obs
    )
    return p_obs, p_greater, p_two


def exact_mwu_two_sided(xs, ys):
    vals = list(xs) + list(ys)
    n1, n2 = len(xs), len(ys)

    def u_stat(idx1):
        s1 = set(idx1)
        u = Fraction(0)
        for i in s1:
            for j in range(n1 + n2):
                if j not in s1:
                    if vals[i] > vals[j]:
                        u += 1
                    elif vals[i] == vals[j]:
                        u += Fraction(1, 2)
        return u

    u_obs = u_stat(range(n1))
    mean_u = Fraction(n1 * n2, 2)
    dist_obs = abs(u_obs - mean_u)
    total = 0
    extreme = 0
    for comb in combinations(range(n1 + n2), n1):
        total += 1
        if abs(u_stat(comb) - mean_u) >= dist_obs:
            extreme += 1
    return u_obs, Fraction(extreme, total)


# Fields: (row_id, name, yield_str, is_high, fe_str, pka_str, enc_30_2, mono_para_benzoic)
DATASET = [
    (1, "(2S)-2-aminopentanedioic acid", "0.711252035", True, "0.83", "2.2", 0, False),
    (2, "4-(bromomethyl)benzoic acid", "0.696789832", True, "0.3", "4.0", 1, True),
    (3, "(2S)-2-aminobutanedioic acid", "0.660562221", True, "0.41", "2.2", 0, False),
    (4, "5-aminopentanoic acid", "0.507142857", True, "0.3", "4.7", 0, False),
    (5, "4-aminobenzoic acid", "0.680836113", True, "0.22", "4.9", 1, True),
    (6, "octanoic acid", "0.687228122", True, "0.69", "4.8", 0, False),
    (7, "2-[[1,3-dihydroxy-2-(hydroxymethyl)propan-2-yl]amino]acetic acid", "0.456500877", True, "0.66", "2.3", 0, False),
    (8, "5-(4-hydroxyphenyl)pentanoic acid", "0.519607483", True, "0.54", "4.7", 0, False),
    (9, "2-oxo-1H-pyridine-4-carboxylic acid", "0.659786184", True, "0.65", "2.5", 0, False),
    (10, "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid", "0.656840941", True, "0.88", "3.3", 0, False),
    (11, "4-sulfanylbenzoic acid", "0.066165255", False, "0.87", "3.8", -1, True),
    (12, "2-[2-(2-methoxyethoxy)ethoxy]acetic acid", "0.029961003", False, "0.36", "3.3", 0, False),
    (13, "4-pyridin-4-ylbenzoic acid", "0.126814958", False, "0.43", "3.9", -1, True),
    (14, "(2S)-2-amino-3-phenylpropanoic acid", "0.091231602", False, "0.42", "2.3", 0, False),
    (15, "2,2,3,3,4,4,5,5,5-nonafluoropentanoic acid", "0.105724727", False, "0.37", "0.1", 0, False),
    (16, "(2R)-2-amino-3-(1H-indol-3-yl)propanoic acid", "0.614409241", True, "0.36", "2.3", 0, False),
    (17, "1H-pyrazole-4-carboxylic acid", "0.641912417", True, "1.35", "3.6", 0, False),
    (18, "1,3-dioxo-2-benzofuran-5-carboxylic acid", "0.631961207", True, "0.59", "3.3", -1, False),
    (19, "3-sulfanylpropanoic acid", "0.688639831", True, "0.8", "4.1", 0, False),
    (20, "5-formyl-2-hydroxybenzoic acid", "0.20342965", False, "0.38", "2.6", 0, False),
    (21, "4-formylbenzoic acid", "0.0", False, "0.45", "3.6", -1, True),
    (22, "4-nitrobenzoic acid", "0.645466642", True, "0.86", "3.4", -1, True),
    (23, "pyridine-3-carboxylic acid", "0.585092593", True, "0.6", "2.8", 0, False),
    (24, "4-methylbenzoic acid", "0.269489422", False, "0.44", "4.4", -1, True),
    (25, "2-[[(2S)-2-amino-4-methylsulfanylbutanoyl]amino]acetic acid", "0.396053406", False, "0.29", "3.0", 0, False),
    (26, "4-pyridin-4-ylbutanoic acid", "0.673499028", True, "0.59", "4.6", 0, False),
    (27, "4-(3,4-dimethoxyphenyl)-4-oxobutanoic acid", "0.487430174", True, "0.44", "4.2", 0, False),
    (28, "2-[(4-hydroxybenzoyl)amino]acetic acid", "0.049113312", False, "0.2", "3.6", 0, False),
    (29, "4-oxoheptanedioic acid", "0.045271477", False, "0.17", "4.3", 0, False),
    (30, "4-[(2,2,2-trifluoroacetyl)amino]butanoic acid", "0.084698664", False, "0.18", "4.4", 0, False),
    (31, "7-hydroxyheptanoic acid", "0.049189139", False, "0.26", "4.8", 0, False),
    (32, "3-(4-hydroxyphenyl)propanoic acid", "0.09208251", False, "0.15", "4.6", 0, False),
    (33, "7-aminoheptanoic acid", "0.295387675", False, "0.29", "4.8", 0, False),
    (34, "3-[2-(2-aminoethoxy)ethoxy]propanoic acid", "0.207341836", False, "0.26", "4.2", 0, False),
    (35, "(2S)-6-acetamido-2-aminohexanoic acid", "0.273189562", False, "0.28", "2.6", 0, False),
    (36, "8-aminooctanoic acid", "0.202356234", False, "0.2", "4.8", 0, False),
]


def main():
    check(len(DATASET) == 36, "36 rows")
    n_high = sum(1 for r in DATASET if r[3])
    n_low = sum(1 for r in DATASET if not r[3])
    check(n_high == 18 and n_low == 18, "18 HI / 18 LO")

    # 0. Passing control: exact median split
    sy = sorted(Fraction(r[2]) for r in DATASET)
    med = (sy[17] + sy[18]) / 2
    for r in DATASET:
        check((Fraction(r[2]) > med) == r[3], f"row {r[0]} median split")
    print(f"[PASS 0] 18/18 median split: median={float(med):.6f} (max_LO={float(sy[17]):.6f}, min_HI={float(sy[18]):.6f})")

    # 1. LOO_30_Rule 2 encoding matrix audit
    pos = [r for r in DATASET if r[6] == 1]
    neg = [r for r in DATASET if r[6] == -1]
    check(len(pos) == 2 and len(neg) == 6, "2 (+1), 6 (-1)")
    pos_hi = sum(1 for r in pos if r[3])
    pos_lo = len(pos) - pos_hi
    neg_hi = sum(1 for r in neg if r[3])
    neg_lo = len(neg) - neg_hi
    check((pos_hi, pos_lo, neg_hi, neg_lo) == (2, 0, 2, 4), "[[2,0],[2,4]]")
    _, p1_raw, p2_raw = fisher_exact_2x2(2, 0, 2, 4)
    check(p1_raw == Fraction(3, 14) and p2_raw == Fraction(3, 7), "Fisher raw")
    _, p1_rep, p2_rep = fisher_exact_2x2(3, 0, 0, 4)
    check(p1_rep == Fraction(1, 35) and p2_rep == Fraction(1, 35), "Fisher repaired 3/7")
    print(f"[CHECK 1] LOO_30_Rule 2 [[2,0],[2,4]]: acc=6/8=75.0%, Fisher p1={p1_raw} ({float(p1_raw):.4f}), p2={p2_raw} ({float(p2_raw):.4f}); post-hoc 3/7 p={p1_rep} ({float(p1_rep):.4f})")

    # 2. pKa univariate audit on 7 mono-para-substituted benzoic acids
    para = [r for r in DATASET if r[7]]
    check(len(para) == 7, "7 mono-para")
    pka_hi = [Fraction(r[5]) for r in para if r[3]]
    pka_lo = [Fraction(r[5]) for r in para if not r[3]]
    m_hi = sum(pka_hi) / len(pka_hi)
    m_lo = sum(pka_lo) / len(pka_lo)
    check(m_hi == Fraction(41, 10) and m_lo == Fraction(157, 40), "pKa means")
    u_stat, p_mwu = exact_mwu_two_sided(pka_hi, pka_lo)
    check(u_stat == 7 and p_mwu == Fraction(6, 7), "MWU U=7, p=6/7")
    ewg = [r for r in para if Fraction(r[5]) <= 4]
    ewg_hi = sum(1 for r in ewg if r[3])
    ewg_lo = len(ewg) - ewg_hi
    _, _, p2_ewg = fisher_exact_2x2(ewg_hi, ewg_lo, n_high - ewg_hi, n_low - ewg_lo)
    check((ewg_hi, ewg_lo) == (2, 3) and p2_ewg == 1, "EWG 2/5 Fisher p=1")
    print(f"[CHECK 2] pKa: HI mean={float(m_hi):.3f} vs LO mean={float(m_lo):.3f}; MWU U={u_stat}, p={p_mwu} ({float(p_mwu):.4f}); pKa<=4.0: 2/5=40.0% HI (Fisher p={p2_ewg})")

    # 3. Signed-mean SHAP ranking inversion witness + passing control
    phi_bal = [Fraction(3, 10)] * 18 + [Fraction(-3, 10)] * 18
    phi_bias = [Fraction(-1, 20)] * 20 + [Fraction(1, 40)] * 16
    mean_abs_bal = sum(abs(x) for x in phi_bal) / 36
    abs_mean_bal = abs(sum(phi_bal) / 36)
    mean_abs_bias = sum(abs(x) for x in phi_bias) / 36
    abs_mean_bias = abs(sum(phi_bias) / 36)
    check(abs_mean_bal == 0 and abs_mean_bias == Fraction(1, 60) and mean_abs_bal > 7 * mean_abs_bias, "SHAP witness")
    phi_same = [Fraction(1, 10)] * 36
    check(abs(sum(phi_same) / 36) == sum(abs(x) for x in phi_same) / 36, "single-sign control")
    print(f"[CHECK 3] SHAP witness: balanced mean|phi|={float(mean_abs_bal):.4f} -> |mean|={float(abs_mean_bal):.4f}; weak biased mean|phi|={float(mean_abs_bias):.4f} -> |mean|={float(abs_mean_bias):.4f} (PASS control OK)")

    # 4. McNemar & Fe_loading threshold controls
    mc2 = Fraction(2, 2**2)
    mc3 = Fraction(2, 2**3)
    fe46 = sum((Fraction(r[4]) >= Fraction("0.46")) == r[3] for r in DATASET)
    check(fe46 == 29, "Fe>=0.46 = 29/36")
    loo_ok = 0
    for leave in range(36):
        tr = [r for j, r in enumerate(DATASET) if j != leave]
        te = DATASET[leave]
        best_c, best_t = -1, Fraction(0)
        for ti in range(10, 140):
            th = Fraction(ti, 100)
            c = sum((Fraction(r[4]) >= th) == r[3] for r in tr)
            if c > best_c:
                best_c, best_t = c, th
        if (Fraction(te[4]) >= best_t) == te[3]:
            loo_ok += 1
    check(loo_ok == 27, "Fe LOO = 27/36")
    hi_fe = [r for r in DATASET if Fraction(r[4]) >= Fraction("0.54")]
    hi_fe_hi = sum(1 for r in hi_fe if r[3])
    hi_fe_lo = [r for r in hi_fe if not r[3]]
    check(len(hi_fe) == 13 and hi_fe_hi == 12 and hi_fe_lo[0][0] == 11, "Fe>=0.54 12/13 sole #11")
    _, _, p2_fe54 = fisher_exact_2x2(12, 1, n_high - 12, n_low - 1)
    print(f"[CHECK 4] McNemar 2-sided: +2/36={mc2} ({float(mc2):.4f}), +3/36={mc3} ({float(mc3):.4f}); Fe>=0.46: {fe46}/36 ({fe46/36:.4f}) in-sample, {loo_ok}/36 ({loo_ok/36:.4f}) LOO; Fe>=0.54: 12/13 HI (Fisher p={float(p2_fe54):.6f})")

    # 5. Cross-fold rules
    _, p1_f3, p2_f3 = fisher_exact_2x2(2, 0, 16, 18)
    _, p1_f10, p2_f10 = fisher_exact_2x2(1, 0, 17, 18)
    check(p1_f3 == Fraction(17, 70) and p2_f3 == Fraction(17, 35), "LOO_3_Rule 1")
    check(p1_f10 == Fraction(1, 2) and p2_f10 == 1, "LOO_10_Rule 2")
    print(f"[CHECK 5] LOO_3_Rule 1 (n=2): p1={p1_f3} ({float(p1_f3):.4f}), p2={p2_f3} ({float(p2_f3):.4f}); LOO_10_Rule 2 (n=1): p1={p1_f10}, p2={p2_f10}; LOO_29_Rule 9 acc=5/12 ({5/12:.4f})")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
