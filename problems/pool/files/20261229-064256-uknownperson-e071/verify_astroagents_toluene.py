#!/usr/bin/env python3
"""Independent pure-stdlib verifier for legacy-9757e14b8b1e (arXiv:2503.23170v1).

Verifies:
1. Peak 7 toluene absence from Orgueil & overlap of Peaks 1/2/3/8 in prompt.txt.
2. Operational PAH criterion (C & H only, >=2 fused aromatic rings) on H_final_four's
   five named classes (with biphenyl non-fused negative control).
3. Table 1 Claude n=48 mean 7.20 impossibility under single-rater integer 0-10
   scoring, half-integer witness, Gemini n=101 unique integer sums, and population
   SD of the 6 criterion means vs Jensen's lower bound for across-hypothesis SD.
4. Table 2 (5 rows vs caption 'four', Row #4 fails both cutoffs) & Abstract 36%/66%
   Gemini-only vs pooled 149-hypothesis rates.

Zero third-party dependencies. Byte-identical LF output under `-I -B` and `-I -B -O`.
"""

from fractions import Fraction
import math
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")

    # 1. Public input table (prompt.txt, Peaks 1-9)
    meteorites = {"Orgueil", "ALH 83100", "LON 94101", "Aguas Zarcas", "Murchison", "Jbilet Winselwan", "LEW 85311", "EET 96029"}
    terrestrial = {"Lignite Soil", "Green River Shale soil", "Antarctica Soil", "Atacama", "Rio Tinto Soil", "Jarosite Soil", "Murchison Soil", "Utah soil", "GSFC soil", "Iceland Soil"}
    peaks = {
        1: ("Naphthalene", {"Orgueil", "ALH 83100", "LON 94101", "Aguas Zarcas", "Murchison", "Jbilet Winselwan", "LEW 85311", "Green River Shale soil", "Lignite Soil"}),
        2: ("2-Methyl naphthalene", {"Orgueil", "ALH 83100", "LON 94101", "Murchison", "Jbilet Winselwan", "LEW 85311", "Green River Shale soil"}),
        3: ("GC contaminant", {"Iceland Soil", "Jarosite Soil", "Antarctica Soil", "Green River Shale soil", "Lignite Soil", "Utah soil", "Murchison Soil", "Orgueil", "Murchison", "LEW 85311"}),
        7: ("Toluene", {"ALH 83100", "LON 94101", "Murchison", "LEW 85311"}),
        8: ("1-Methyl naphthalene", {"Orgueil", "ALH 83100", "Murchison", "LEW 85311"}),
    }
    require("Orgueil" not in peaks[7][1] and "LEW 85311" in peaks[7][1], "Peak 7")
    require(len(peaks[2][1] & meteorites) == 6 and "Green River Shale soil" in peaks[2][1], "Peak 2")
    require(len(peaks[8][1] & meteorites) == 4 and len(peaks[1][1] & meteorites) == 7, "Peaks 8/1")
    require("Orgueil" in peaks[3][1] and "LEW 85311" in peaks[3][1], "Peak 3")
    print("[1] Peak 7 Toluene lacks Orgueil (4/8 meteorites, 0/10 terrestrial); 2-MN=6/8+shale, 1-MN=4/8, Naph=7/8+2/10, GC-contam shared")

    # 2. Operational PAH criterion (with biphenyl negative control)
    def is_pah(hetero, fused_arom):
        return hetero == 0 and fused_arom >= 2

    require(not is_pah(0, 1), "biphenyl/toluene negative control")
    species = [("Toluene", 0, 1), ("Methylnaphthalenes", 0, 2), ("Acenaphthene", 0, 2),
               ("Dibenzothiophene", 1, 3), ("Trimethylnaphthalene", 0, 2)]
    non_pah = [nm for nm, het, fr in species if not is_pah(het, fr)]
    require(non_pah == ["Toluene", "Dibenzothiophene"], "non-PAH")
    print(f"[2] Non-PAHs in 'these PAHs': {len(non_pah)}/5 ({', '.join(non_pah)}); biphenyl control=False")

    # 3. Table 1 exact arithmetic
    c_iters = [5, 5, 5, 5, 5, 4, 4, 5, 5, 5]
    g_iters = [11, 14, 12, 10, 7, 13, 10, 7, 8, 9]
    require(sum(c_iters) == 48 and sum(g_iters) == 101, "iter totals")

    lo, hi = Fraction("7.20") - Fraction(1, 200), Fraction("7.20") + Fraction(1, 200)
    int_hits = [k for k in range(481) if lo <= Fraction(k, 48) <= hi]
    require(int_hits == [], "Claude 7.20 int impossibility")
    wit = [1.0] * 5 + [6.5] * 13 + [8.0] * 1 + [8.5] * 28 + [10.0] * 1
    wm = sum(wit) / 48.0
    wsd = math.sqrt(sum((x - wm) ** 2 for x in wit) / 48.0)
    require(len(wit) == 48 and round(wm, 2) == 7.20 and round(wsd, 2) == 2.30, "half-int witness")

    c_means = [2.75, 7.60, 7.20, 6.75, 7.60, 7.60]
    g_means = [4.26, 6.19, 5.92, 5.79, 6.01, 5.86]
    g_sums = []
    for mv in g_means:
        mf = Fraction(str(mv))
        ks = [k for k in range(1011) if mf - Fraction(1, 200) <= Fraction(k, 101) <= mf + Fraction(1, 200)]
        require(len(ks) == 1, f"Gemini unique int sum {mv}")
        g_sums.append(ks[0])
    require(g_sums == [430, 625, 598, 585, 607, 592], "Gemini sums")

    def pop_stats(vals):
        mu = sum(vals) / len(vals)
        return mu, math.sqrt(sum((x - mu) ** 2 for x in vals) / len(vals))

    cmu, csd = pop_stats(c_means)
    gmu, gsd = pop_stats(g_means)
    require(round(cmu, 2) == 6.58 and round(csd, 2) == 1.74, "Claude overall")
    require(round(gmu, 2) == 5.67 and round(gsd, 2) == 0.64, "Gemini overall")

    mu_max = 5.675
    m_rem = (101 * mu_max - 24 * 7.5 - 12 * (40.0 / 6.0)) / 65.0
    sd_36 = math.sqrt((24 * (7.5 - mu_max) ** 2 + 12 * (40.0 / 6.0 - mu_max) ** 2) / 101.0)
    sd_jensen = math.sqrt((24 * (7.5 - mu_max) ** 2 + 12 * (40.0 / 6.0 - mu_max) ** 2 + 65 * (m_rem - mu_max) ** 2) / 101.0)
    require(sd_36 > 0.952 and sd_jensen > 1.175 > 0.64, "Jensen bound")
    print(f"[3] Claude 7.20 int n=48 hits={int_hits} (345/48={345/48:.4f}, 346/48={346/48:.4f}); half-int witness={wm:.4f}+-{wsd:.4f}")
    print(f"    Gemini int sums={g_sums}; pop_SD(6 means): C={csd:.4f}, G={gsd:.4f}; Jensen SD_hyp LB={sd_jensen:.4f} (36-term={sd_36:.4f}) >> 0.64")

    # 4. Table 2 & Abstract
    r4_mean = Fraction(8 + 8 + 7 + 8 + 8, 5)
    require(r4_mean == Fraction(39, 5) and r4_mean < 8 and 4 < 5, "Row #4")
    require(Fraction(36, 101) * 100 > 35.6 and Fraction(24, 36) == Fraction(2, 3), "Gemini-only")
    require(Fraction(60, 149) * 100 > 40.2 and Fraction(24, 60) == Fraction(2, 5), "Pooled")
    print(f"[4] Table 2: 5 rows vs 'four', Row #4 nov=4/10, mean={float(r4_mean):.2f}/10; Abstract 36/101={36/101*100:.2f}%, 24/36={24/36*100:.2f}%; Pooled 60/149={60/149*100:.2f}%, 24/60=40.0%; cond 9/48={9/48*100:.2f}%")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
