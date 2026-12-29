"""Portable independent arithmetic and statistical verification for
pool/legacy-e03dfeea2b53 (Claude Conjectures #39, Mucorales DNA swarm).

Pure Python standard library (fractions, math). Safe under -I -B and -I -B -O.
"""

from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def hypergeom_pmf(k, n1, n2, m):
    return Fraction(math.comb(n1, k) * math.comb(n2, m - k), math.comb(n1 + n2, m))


def fisher_two_sided(a, b, c, d):
    r1, r2, c1 = a + b, c + d, a + c
    lo, hi = max(0, c1 - r2), min(r1, c1)
    p_obs = hypergeom_pmf(a, r1, r2, c1)
    p_two = sum(
        hypergeom_pmf(x, r1, r2, c1)
        for x in range(lo, hi + 1)
        if hypergeom_pmf(x, r1, r2, c1) <= p_obs
    )
    return min(p_two, Fraction(1))


def binom_tail_upper(k, n, p):
    return min(1.0, sum(
        math.exp(
            math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
            + i * math.log(p) + (n - i) * math.log(1.0 - p)
        )
        for i in range(k, n + 1)
    ))


def binom_tail_lower(k, n, p):
    return min(1.0, sum(
        math.exp(
            math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
            + i * math.log(p) + (n - i) * math.log(1.0 - p)
        )
        for i in range(0, k + 1)
    ))


def clopper_pearson(k, n, alpha=0.05):
    half = alpha / 2.0
    if k == 0:
        lo = 0.0
    else:
        a, b = 0.0, k / n
        for _ in range(80):
            mid = 0.5 * (a + b)
            if binom_tail_upper(k, n, mid) > half:
                b = mid
            else:
                a = mid
        lo = 0.5 * (a + b)
    if k == n:
        hi = 1.0
    else:
        a, b = k / n, 1.0
        for _ in range(80):
            mid = 0.5 * (a + b)
            if binom_tail_lower(k, n, mid) > half:
                a = mid
            else:
                b = mid
        hi = 0.5 * (a + b)
    return lo, hi


def poisson_cdf(k, lam):
    term = math.exp(-lam)
    s = term
    for i in range(1, k + 1):
        term *= lam / i
        s += term
    return s


def poisson_ucb(k, alpha=0.05):
    a, b = float(k), float(k) + 20.0
    while poisson_cdf(k, b) > alpha:
        b *= 2.0
    for _ in range(80):
        mid = 0.5 * (a + b)
        if poisson_cdf(k, mid) > alpha:
            a = mid
        else:
            b = mid
    return 0.5 * (a + b)


def main():
    # Closed-form controls
    check(fisher_two_sided(2, 0, 0, 2) == Fraction(1, 3), "Fisher [[2,0],[0,2]] == 1/3")
    check(abs(poisson_ucb(0, 0.05) - (-math.log(0.05))) < 1e-11, "Poisson UCB k=0 == -ln(0.05)")
    print("[CTRL] Fisher [[2,0],[0,2]]=1/3, Poisson UCB(0)=-ln(0.05) exact")

    # 1. Census, held-out, pairwise replicate discordance, RNAP & spore contigs
    prev_lo, prev_hi = clopper_pearson(235, 1101)
    p_allied = float(fisher_two_sided(235, 866, 0, 22))
    p_held = float(fisher_two_sided(235, 866, 0, 27))
    p_iid = (866 / 1101) ** 27
    p_iid_lo = (1.0 - prev_lo) ** 27
    d_lo, d_hi = clopper_pearson(2, 13)
    print(
        f"[CENSUS] 1351/1123={1351/1123:.3f}, 235/1101={235/1101*100:.2f}% [{prev_lo*100:.2f}%, {prev_hi*100:.2f}%]; "
        f"Fisher allied={p_allied:.5f}, heldout={p_held:.5f}, P_iid(0/27)={p_iid:.5f} (lo={p_iid_lo:.5f}); "
        f"discord 2/13={2/13*100:.2f}% [{d_lo*100:.2f}%, {d_hi*100:.2f}%]; "
        f"RNAP 39-40/59={39/59*100:.2f}%-{40/59*100:.2f}%; spore 316/521={316/521*100:.2f}% (205 diff)"
    )

    # 2. Long reads & air-sample 5-bp repeat
    p_mp = math.exp(-34)
    or1 = (Fraction(860, 683)) / (Fraction(2, 519))
    or2 = (Fraction(503, 494)) / (Fraction(9, 3361))
    or3 = (Fraction(270, 339)) / (Fraction(3, 200))
    print(
        f"[LONG] 2188/4883={2188/4883*100:.2f}%, 1/84={1/84*100:.2f}%, P(0|34)={p_mp:.2e}; "
        f"OR1={float(or1):.1f}, OR2={float(or2):.1f}, OR3={float(or3):.1f}; "
        f"7.3%/3%={7.3/3:.2f}x; +5bp={566/603*100:.2f}%, {238/288*100:.2f}%"
    )

    # 3. RNA-seq 5' pileup & transposon ratio
    check(216 + 739 == 955 and 216 - 125 == 91, "RNA pileup")
    r_lo = Fraction(10305, 20) * Fraction(39, 61)
    r_hi = Fraction(10305, 20) * Fraction(54, 46)
    print(
        f"[RNA] 955/232={955/232:.3f}x, 232/12={232/12:.2f}, 739/11={739/11:.2f}, "
        f"125/216={125/216*100:.2f}%, 91/(58/3)={91/(58/3):.2f}x, "
        f"20/10325={20/10325*100:.4f}%, ratio={float(r_lo):.1f}x-{float(r_hi):.1f}x"
    )

    # 4. Dairy & M94861.1
    print(
        f"[DAIRY] id={293/543*100:.2f}%/{296/546*100:.2f}%, intact={277/464*100:.2f}%/{278/464*100:.2f}%, "
        f"S1={57/0.12:.1f}x-{57/0.08:.1f}x, S2={57/0.42:.1f}x-{57/0.14:.1f}x; "
        f"M94861.1 GC=220/1283={220/1283*100:.2f}%"
    )

    # 5. Iceman aDNA & conditional Poisson molecular clock
    dmg_lo, dmg_hi = clopper_pearson(117, 1022)
    lam_lo = 249471 * 1e-8 * 5300
    lam_hi = 249471 * 1.2e-7 * 5300
    p_k2_lo = poisson_cdf(2, lam_lo)
    lam_95 = poisson_ucb(2, 0.05)
    mu_95 = lam_95 / (249471 * 5300)
    t_lo = lam_95 / (249471 * 1e-8)
    t_hi = lam_95 / (249471 * 1.2e-7)
    exp_chr = 249471 * 490 / 1e6
    check(abs(lam_lo - 13.221963) < 1e-6 and abs(lam_hi - 158.663556) < 1e-6, "Iceman lambda")
    print(
        f"[ICEMAN] 117/1022={117/1022*100:.2f}% [{dmg_lo*100:.2f}%, {dmg_hi*100:.2f}%]; "
        f"212/229={212/229*100:.2f}%, 178/229={178/229*100:.2f}%, 36/229={36/229*100:.2f}%; "
        f"lam={lam_lo:.2f}-{lam_hi:.2f}, P(K<=2|lam_lo)={p_k2_lo:.2e}, UCB(2)={lam_95:.4f}, "
        f"mu<{mu_95:.2e}, T<{t_lo:.1f}/{t_hi:.1f} yr, host_chr={exp_chr:.2f}"
    )
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
