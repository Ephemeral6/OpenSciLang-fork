"""Portable independent arithmetic and statistical verification for
pool/legacy-607501b76bfa (Claude Conjectures #290, MC38 origin).

Pure Python standard library (fractions, math). Safe under -I -B and -I -B -O.
"""

from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def log_comb(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def log10_binom_cdf_le(k_max, n, p):
    ln_terms = [
        log_comb(n, k) + k * math.log(p) + (n - k) * math.log(1.0 - p)
        for k in range(k_max + 1)
    ]
    m = max(ln_terms)
    return (m + math.log(sum(math.exp(t - m) for t in ln_terms))) / math.log(10.0)


def fisher_two_sided_log10_p(a, b, c, d):
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    ln_denom = log_comb(n, c1)

    def ln_hyper(x):
        return log_comb(r1, x) + log_comb(r2, c1 - x) - ln_denom

    ln_obs = ln_hyper(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    ln_tail = [ln_hyper(x) for x in range(lo, hi + 1) if ln_hyper(x) <= ln_obs + 1e-12]
    m = max(ln_tail)
    return (m + math.log(sum(math.exp(t - m) for t in ln_tail))) / math.log(10.0)


def main():
    # Positive control: exact Fisher [[3,0],[0,3]] -> 1/10 (log10 = -1.0)
    lp_ctrl = fisher_two_sided_log10_p(3, 0, 0, 3)
    check(abs(lp_ctrl - (-1.0)) < 1e-11, "Fisher control [[3,0],[0,3]]")
    print(f"[CTRL] Fisher [[3,0],[0,3]] = {10**lp_ctrl:.4f} (exact 0.1000)")

    # 1. Genotyping cohort (126 studies)
    A, B, C, F4, un = 54, 46, 4, 2, 20
    assigned, total = A + B + C + F4, A + B + C + F4 + un
    check(assigned == 106 and total == 126, "genotyping totals")
    check(Fraction(assigned, total) == Fraction(53, 63), "106/126 = 53/63")
    check(Fraction(A + B, total) == Fraction(50, 63), "100/126 = 50/63")
    check(Fraction(A + B, assigned) == Fraction(50, 53), "100/106 = 50/53")
    print(
        f"[COHORT] assigned={assigned}/{total} ({assigned/total*100:.2f}%), "
        f"A+B={A+B}/{total} ({(A+B)/total*100:.2f}%), A+B/assigned={A+B}/{assigned} ({(A+B)/assigned*100:.2f}%)"
    )

    # 2. Census (734 studies) & markers (666)
    census_ass, census_un = 547, 187
    check(census_ass + census_un == 734, "census total")
    lp_329 = log10_binom_cdf_le(1, 666, 0.329)
    lp_050 = log10_binom_cdf_le(1, 666, 0.05)
    check(abs(lp_329 - (-112.8875)) < 1e-3 and abs(lp_050 - (-13.2791)) < 1e-3, "binom benchmark")
    print(
        f"[MARKERS] 1/666={1/666*100:.2f}%, fourth_census=2/547 ({2/547*100:.2f}%), "
        f"2/734 ({2/734*100:.2f}%); toy binom log10(p): p=0.329->{lp_329:.1f}, p=0.05->{lp_050:.1f}"
    )

    # 3. Germline discordance (100/7442 vs 0/12221)
    ab_f = Fraction(100, 7442)
    den_r = Fraction(7442, 12221)
    lp_g = fisher_two_sided_log10_p(100, 7342, 0, 12221)
    check(ab_f == Fraction(50, 3721), "50/3721")
    check(abs(lp_g - (-42.3767)) < 1e-3, "germline Fisher")
    print(
        f"[GERMLINE] A vs B = {ab_f} ({float(ab_f)*100:.4f}%), A vs A = 0/12221 (0%), "
        f"denom_ratio={float(den_r)*100:.2f}%, Fisher log10(p)={lp_g:.2f}"
    )

    # 4. Tier-1 primary source fractions
    efr_tv, efr_ca, efr_tot = 4775, 2759, 5931
    check(2585 + 158 == 2743, "Efremova nonsynonymous")
    check(Fraction(4, 18) == Fraction(2, 9), "Cellosaurus STR conflicts")
    check(Fraction(2, 35) * 100 > 5 and 35 + 34 == 69, "PRJNA1378553 runs")
    check(38 + 38 + 35 == 111, "GSE25192 samples")
    print(
        f"[PRIMARY] Efremova Tv={efr_tv}/{efr_tot} ({efr_tv/efr_tot*100:.2f}%), "
        f"C>A={efr_ca}/{efr_tot} ({efr_ca/efr_tot*100:.2f}%); "
        f"Schrors fusions=2/37 ({2/37*100:.2f}%); STR=4/18 ({4/18*100:.2f}%); "
        f"PRJNA1378553=2/35 ({2/35*100:.2f}%)"
    )

    # 5. Response / composition / TCR
    lp_skew = fisher_two_sided_log10_p(54, 46, 107, 38)
    p_skew = 10.0 ** lp_skew
    tcr_or = Fraction(20 * 57, 7 * 1)
    lp_tcr = fisher_two_sided_log10_p(20, 7, 1, 57)
    check(abs(p_skew - 0.001633) < 1e-5, "cohort skew Fisher")
    check(tcr_or == Fraction(1140, 7), "TCR OR")
    print(
        f"[RESPONSE] 59/63={59/63*100:.2f}%, wider A={107/145*100:.2f}%, "
        f"illustrative Fisher p={p_skew:.6f}, cure_ratio=16/6={16/6:.2f}x; "
        f"TCR OR={tcr_or} ({float(tcr_or):.2f}), log10(p)={lp_tcr:.2f}"
    )
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
