#!/usr/bin/env python3
"""Independent pure-stdlib verifier for legacy-57a9773d2e05.

Recomputes:
1. Direct RNA counts (orb-weavers 53/78, Limulus 83+117+6=206, HK 1/1449),
   exact two-sided Fisher test and odds ratio, and Fig. 1b SVG geometry.
2. Iso-Seq cDNA (SRP333519) ratios, BTB-BTB residual vs HK arithmetic ratio,
   and velvet spider BTB-carrying fraction.
3. House spider branch-junction 437:13 run imbalance (conditional binomial
   P(10,0|N=10) and plug-in Poisson P(0)), plus 3-study ENA count (4+49+10=63).
4. Primary NCBI assembly unplaced residuals, interspecies size divergence
   (T. clavipes/T. clavata vs T. antipodiana), SRP155914 6/22 ONT sum and share,
   PRJNA1051539 conspecific Limulus ONT WGS depth, and Shingate 4855/34966.
5. Exon conservation fractions, harvestman tandem-row exact Fisher test/OR,
   and Fig. 2b SVG geometry + independent 45% comparison across 6 spider families.

Zero third-party dependencies. Byte-identical LF output under `-I -B` and `-I -B -O`.
"""

from fractions import Fraction
import math
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def fisher_exact_2s(a, b, c, d):
    require(min(a, b, c, d) >= 0 and (a + b + c + d) > 0, "invalid 2x2 table")
    r1, r2, c1 = a + b, c + d, a + c
    denom = math.comb(r1 + r2, c1)

    def prob(x):
        return Fraction(math.comb(r1, x) * math.comb(r2, c1 - x), denom)

    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return sum((prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs), Fraction(0))


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")

    # 0. Engine controls
    require(fisher_exact_2s(3, 0, 0, 3) == Fraction(1, 10), "ctrl F(3,0,0,3)")
    require(fisher_exact_2s(10, 10, 10, 10) == Fraction(1, 1), "ctrl balanced")
    print("[0] Closed-form Fisher controls PASSED")

    # 1. Direct RNA & Fig. 1b SVG geometry (x0=208, x80=396 -> 47/20 px/%)
    px1b = Fraction(396 - 208, 80)
    orb_f = Fraction(53, 78)
    lim_inter_f = Fraction(83, 206)
    lim_same_f = Fraction(117 + 6, 206)
    lim_cis_f = Fraction(6, 206)
    hk_f = Fraction(1, 1449)
    or_lim_hk = Fraction(83 * 1448, 123 * 1)
    p_lim_hk = float(fisher_exact_2s(83, 123, 1, 1448))
    require(px1b == Fraction(47, 20) and 83 + 117 + 6 == 206, "1b scale/sum")
    require(abs(float(Fraction("159.679") / px1b) - float(orb_f) * 100) < 0.001, "1b orb svg")
    require(abs(float(Fraction("94.6845") / px1b) - float(lim_inter_f) * 100) < 0.001, "1b lim svg")
    require(abs(float(Fraction("0.162181") / px1b) - float(hk_f) * 100) < 0.0005, "1b hk svg")
    require(or_lim_hk == Fraction(120184, 123) and 1.9e-81 < p_lim_hk < 2.1e-81, "lim vs hk")
    print(f"[1] orb=53/78 ({float(orb_f)*100:.2f}%), Lim=83/206 ({float(lim_inter_f)*100:.2f}%), same={lim_same_f} ({float(lim_same_f)*100:.2f}%), cis={lim_cis_f} ({float(lim_cis_f)*100:.2f}%)")
    print(f"    HK=1/1449 ({float(hk_f)*100:.4f}%), Lim vs HK OR={or_lim_hk}={float(or_lim_hk):.2f}, p={p_lim_hk:.3e}")

    # 2. Iso-Seq cDNA (SRP333519)
    btb_res_f = Fraction(10, 315)
    raw_ratio = btb_res_f / hk_f
    p_btb_hk = float(fisher_exact_2s(10, 305, 1, 1448))
    p_tar_btb = float(fisher_exact_2s(41, 5, 10, 305))
    require(btb_res_f == Fraction(2, 63) and raw_ratio == 46, "btb/hk ratio")
    require(Fraction(33, 54) == Fraction(11, 18) and Fraction(30, 525) == Fraction(2, 35), "velvet")
    require(2.7e-7 < p_btb_hk < 2.8e-7 and p_tar_btb < 1e-35, "btb fisher")
    print(f"[2] P.murinus=41/46 ({41/46*100:.2f}%), BTB-BTB residual=10/315 ({10/315*100:.2f}%, raw ratio to HK={raw_ratio}x, p={p_btb_hk:.3e})")
    print(f"    S.tibialis=33/54 ({33/54*100:.2f}%), BTB-carrying last-exon=30/525 ({30/525*100:.2f}%)")

    # 3. House spider branch-junction run imbalance (437 vs 13)
    p_cond_binom = float(Fraction(437, 450) ** 10)
    lam_dna = 130 / 437
    p_pois0 = math.exp(-lam_dna)
    listed_rna = 4 + 49 + 10
    require(listed_rna == 63 and 437 - listed_rna == 374 and 426 + 13 == 439, "ENA pt counts")
    require(0.7458 < p_cond_binom < 0.7460 and 0.7426 < p_pois0 < 0.7428, "run imbalance probs")
    print(f"[3] 437:13 ratio={437/13:.2f}x, P(10,0|N=10)={p_cond_binom:.4f}, Poisson E[DNA]={lam_dna:.4f}, P(0)={p_pois0:.4f}")
    print(f"    3 studies P.tep RNA={listed_rna}/437 ({listed_rna/437*100:.2f}%, gap={437-listed_rna}), +2 Hi-C; taxid 114398=426+13=439")

    # 4. Assemblies & DNA depths
    lim_tot, lim_chr = 1_953_714_216, 1_866_915_982
    lim_unp = lim_tot - lim_chr
    lim_gap = 16_394 - 13_405
    tt_tot, tt_chr, tt_mt = 2_167_470_406, 2_052_287_843, 15_008
    tt_unp = tt_tot - tt_chr
    cited_tt_bp = 11_654_108_276 + 10_383_632_992 + 10_296_068_723 + 10_161_268_983 + 9_402_838_212 + 9_365_956_555
    cited_tt_reads = 820_260 + 756_320 + 729_331 + 715_786 + 605_599 + 612_583
    all_tt_bp = 166_019_818_629
    lim_wgs_bp = 43_819_447_892 + 32_170_699_724 + 15_786_360_119 + 9_848_228_289 + 8_872_110_688
    lim_hemo_bp = 32_170_699_724
    ta_tot, ta_chr = 2_294_533_288, 2_260_593_795
    tclavipes_tot, tclavata_tot = 2_874_350_602, 2_497_895_991

    require(lim_unp == 86_798_234 and lim_gap == 2_989, "Lim unplaced/gap")
    require(tt_unp == 115_182_563 and tt_tot + tt_mt == 2_167_485_414, "Tt unplaced/MT")
    require(cited_tt_bp == 61_263_873_741 and cited_tt_reads == 4_239_879, "SRP155914 6-run")
    require(lim_wgs_bp == 110_496_846_712, "PRJNA1051539 WGS")
    print(f"[4] Lim unplaced={lim_unp/1e6:.2f} Mb ({lim_unp/lim_tot*100:.2f}%, 13,379 scafs, ~{lim_gap} gaps)")
    print(f"    Tt unplaced={tt_unp/1e6:.2f} Mb ({tt_unp/tt_tot*100:.2f}%, 191 scafs, +MT={tt_tot+tt_mt:,} bp), Shingate dups=4855/34966 ({4855/34966*100:.2f}%)")
    print(f"    SRP155914 6/22 ONT={cited_tt_bp/1e9:.2f}/{all_tt_bp/1e9:.2f} Gb ({cited_tt_bp/all_tt_bp*100:.2f}%, {cited_tt_bp/tt_tot:.2f}x vs {all_tt_bp/tt_tot:.2f}x, mean={cited_tt_bp/cited_tt_reads:.0f} bp)")
    print(f"    PRJNA1051539 Lim ONT WGS={lim_wgs_bp/1e9:.2f} Gb ({lim_wgs_bp/lim_tot:.2f}x, hemolymph={lim_hemo_bp/1e9:.2f} Gb={lim_hemo_bp/lim_tot:.2f}x)")
    print(f"    T.antipodiana unplaced={(ta_tot-ta_chr)/1e6:.2f} Mb; T.clavipes=+{(tclavipes_tot-ta_tot)/ta_tot*100:.2f}% (antipodiana {(ta_tot-tclavipes_tot)/tclavipes_tot*100:.2f}%); T.clavata=+{(tclavata_tot-ta_tot)/ta_tot*100:.2f}% (antipodiana {(ta_tot-tclavata_tot)/tclavata_tot*100:.2f}%)")

    # 5. Conservation, harvestman Fisher exact, Fig. 2b SVG geometry
    harv_or = Fraction(66 * 807, 42 * 3)
    harv_p = float(fisher_exact_2s(66, 42, 3, 807))
    require(harv_or == Fraction(2959, 7) and 1.32e-67 < harv_p < 1.33e-67, "harvestman")
    px2b = Fraction(721 - 436, 60)
    x_min = (Fraction("649.75") - 436) / px2b
    require(px2b == Fraction(19, 4) and x_min == 45, "2b scale/45")
    fams = [("fam1", 48.6, 230.85), ("fam2", 48.1, 228.47), ("fam3", 47.3, 224.67),
            ("fam4", 44.2, 209.95), ("fam5", 39.9, 189.53), ("dwarf", 43.5, 206.62)]
    for nm, pct, w in fams:
        require(abs(float(Fraction(str(w)) / px2b) - pct) < 0.005, f"2b width {nm}")
    below = [nm for nm, pct, _ in fams if pct < 45.0]
    require(below == ["fam4", "fam5", "dwarf"], "below 45%")
    print(f"[5] HSC cons=88/90 ({88/90*100:.2f}%), acc=84/88 ({84/88*100:.2f}%), no-start=45/88 ({45/88*100:.2f}%), >1Mb=27/90 ({27/90*100:.2f}%)")
    print(f"    harvestman: 66/108 ({66/108*100:.2f}%) vs 3/810 ({3/810*100:.3f}%), OR={harv_or}={float(harv_or):.2f}, p={harv_p:.3e}")
    print(f"    Fig.2b spider families <45%: {len(below)}/6 (50%): {below}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
