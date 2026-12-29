"""Portable independent verification of mathematical, statistical, and transcribed
primary-API quantities for pool/legacy-22d5f49e9a0f (Claude Conjectures #111).

Uses only the Python standard library (fractions, math). Safe under -I -B and -I -B -O.
"""

from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def hypergeom_prob(a, b, c, d):
    n = a + b + c + d
    return Fraction(
        math.comb(a + b, a) * math.comb(c + d, c),
        math.comb(n, a + c),
    )


def fisher_two_sided(a, b, c, d):
    r1 = a + b
    c1 = a + c
    n = a + b + c + d
    p_obs = hypergeom_prob(a, b, c, d)
    lo = max(0, r1 + c1 - n)
    hi = min(r1, c1)
    p_sum = Fraction(0)
    for x in range(lo, hi + 1):
        px = hypergeom_prob(x, r1 - x, c1 - x, n - r1 - c1 + x)
        if px <= p_obs:
            p_sum += px
    return min(p_sum, Fraction(1))


def wilson_ci_95(k, n, z=1.959963984540054):
    check(abs(math.erf(z / math.sqrt(2.0)) - 0.95) < 1e-12, "z critical value")
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
    return center - half, center + half


def main():
    # Positive/negative control for exact two-sided Fisher test: [[3,0],[0,3]] -> 1/10
    p_ctrl = fisher_two_sided(3, 0, 0, 3)
    check(p_ctrl == Fraction(1, 10), "Fisher control [[3,0],[0,3]] == 1/10")
    print(f"[CTRL] Fisher [[3,0],[0,3]] = {p_ctrl} (exact 0.1000)")

    # 1. Common hippo exact ENA bp (verified live from ENA Portal API)
    common = {
        "PRJNA767781_SAMN21971396": 195_000_000_000,
        "PRJNA767781_SAMN21971397": 191_691_314_800,
        "PRJNA767781_SAMN21971398": 195_000_000_000,
        "PRJNA389773": 250_610_807_800,
        "PRJNA399399": 160_336_176_000,
        "PRJNA1142151_HiFi": 550_901_495_574,
        "PRJNA1142151_HiC": 262_646_389_664,
    }
    short_bp = sum(v for k, v in common.items() if not k.startswith("PRJNA1142151"))
    total_common_bp = sum(common.values())
    check(short_bp == 992_638_298_600, "common short-read bp")
    check(total_common_bp == 1_806_186_183_838, "common total bp")

    alpha = 0.05
    cp5 = alpha ** (1.0 / 5)
    cp4 = alpha ** (1.0 / 4)
    hwe4 = 1.0 - math.sqrt(1.0 - cp4)
    hom4 = alpha ** (1.0 / 8)
    check(0.5492 < cp5 < 0.5494 and 0.4728 < cp4 < 0.4730, "carrier LBs")
    check(0.2739 < hwe4 < 0.2740 and 0.6876 < hom4 < 0.6878, "allele LBs")
    print(
        f"[COMMON] short={short_bp} ({short_bp/1e9:.2f} Gb), total={total_common_bp} ({total_common_bp/1e9:.2f} Gb); "
        f"CP LB: n=5 {cp5*100:.2f}%, n=4 {cp4*100:.2f}%, HWE {hwe4*100:.2f}%, hom {hom4*100:.2f}%"
    )

    # 2. Pygmy hippo exact ENA bp + Poisson + CP upper bounds
    pygmy_non_rad = {
        "PRJEB60870_SAMEA112847110": 159_630_107_904,
        "PRJEB60870_SAMEA112847111": 129_337_380_576,
        "PRJEB75318": 184_286_004_034,
        "PRJEB79268": 120_392_218_869,
        "PRJNA694317": 141_777_170_994,
    }
    pygmy_rad = 34_807_885_440
    pygmy_listed = sum(pygmy_non_rad.values())
    pygmy_all = pygmy_listed + pygmy_rad
    check(pygmy_listed == 735_422_882_377 and pygmy_all == 770_230_767_817, "pygmy bp")
    p0_26, p0_33, p0_59 = math.exp(-26), math.exp(-33), math.exp(-59)
    ub2, ub4 = 1.0 - alpha ** (1.0 / 2), 1.0 - alpha ** (1.0 / 4)
    print(
        f"[PYGMY] nonRAD={pygmy_listed} ({pygmy_listed/1e9:.2f} Gb), +RAD={pygmy_all} ({pygmy_all/1e9:.2f} Gb); "
        f"Poisson P(0|26)={p0_26:.2e}, P(0|33)={p0_33:.2e}, joint={p0_59:.2e}; "
        f"CP UB: 0/2 {ub2*100:.2f}%, 0/4 {ub4*100:.2f}%"
    )

    # 3. RefSeq NC_080189.1 deletion & phase-1 CH2 geometry
    del_net = 1127 - 4 * 9
    check(del_net == 1091, "net deletion")
    check(2 + 109 * 3 + 1 == 330, "CH2 phase 1")
    check(2 + 93 == 95 and (93 - 1) // 3 + 1 == 31 and (93 - 1) % 3 + 1 == 3, "A93 coords")
    print(f"[REFSEQ] 2/9={float(Fraction(2,9))*100:.2f}%, net_del={del_net} nt, CH2=2+109*3+1=330, A93=codon31_pos3=exon95")

    # 4. RNA-seq SRR2183469 exact arithmetic & Fisher tests
    share = Fraction(3571, 13324)
    ci_lo, ci_hi = wilson_ci_95(3571, 13324)
    p_a93 = fisher_two_sided(309, 1, 4, 768)
    or_a93 = Fraction(309 * 768, 1 * 4)
    p_44 = fisher_two_sided(17, 12, 0, 26)
    p_47 = fisher_two_sided(22, 7, 2, 24)
    or_47 = Fraction(22 * 24, 7 * 2)
    check(or_a93 == 59328 and or_47 == Fraction(264, 7), "odds ratios")
    print(
        f"[RNASEQ] 3571/13324={float(share)*100:.2f}% Wilson=[{ci_lo*100:.2f}%, {ci_hi*100:.2f}%]; "
        f"79%/share={float(Fraction(79,100)/share):.2f}x, 79%/39%={79/39:.2f}x; "
        f"A93 OR={int(or_a93)} p={float(p_a93):.2e}; Pos44 p={float(p_44):.2e}; "
        f"Pos47 OR={or_47} ({float(or_47):.2f}) p={float(p_47):.2e}"
    )

    # 5. ESMFold2 top-4 H1 ipSAE & comparative assemblies
    top4 = [Fraction("0.01"), Fraction("0.38"), Fraction("0.58"), Fraction("0.70")]
    med = (top4[1] + top4[2]) / 2
    mean = sum(top4) / 4
    check(med == Fraction(12, 25) and mean == Fraction(167, 400), "ESMFold2 stats")
    print(
        f"[STRUCT] top4 median={med} ({float(med):.2f}), mean={mean} ({float(mean):.4f}), "
        f"ratio_vs_0.14={float(med/Fraction(14,100)):.2f}x, cattle_fail=1/3 ({100/3:.2f}%)"
    )
    print(
        f"[COMP] IgG={74/82*100:.2f}% (22/23={22/23*100:.2f}%), "
        f"CH1+ whale={66/67*100:.2f}%, rum={99/100*100:.2f}%, comb={165/167*100:.2f}%"
    )
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
