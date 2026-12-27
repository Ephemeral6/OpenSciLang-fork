"""Independent check of reef-slope water-depth change H in Zuo et al. 2021,
Remote Sens. 13, 2626 (doi:10.3390/rs13132626), against Figure 5 bins.

All inputs are typed by hand from the published PDF (page numbers "x of 18").
Figure 3 categories and Figure 5 bins are my visual readings of the embedded
figure images (not digitised pixel values). Standard library only.
Run: python check_fig5.py
"""

# p.5, Sec. 2.3.2: AR5 likely range (cm) + SCS dynamic SLR (cm)
AR5 = {"2.6": (26, 55), "4.5": (32, 63), "8.5": (45, 82)}
DYN = {"2.6": (-0.2, 2.1), "4.5": (0.6, 2.6), "8.5": (-0.3, 2.5)}
# p.5: printed totals (cm) and rates (mm/yr)
TOT = {("2.6", "min"): 25.8, ("4.5", "min"): 32.6, ("8.5", "min"): 44.7,
       ("2.6", "max"): 57.1, ("4.5", "max"): 65.6, ("8.5", "max"): 84.5}
RATE = {("2.6", "min"): 2.72, ("4.5", "min"): 3.43, ("8.5", "min"): 4.7,
        ("2.6", "max"): 6.01, ("4.5", "max"): 6.91, ("8.5", "max"): 8.89}
# p.8, Table 3 / text: reef-slope accretion rate mean, sd (mm/yr)
SLOPE = {"Xisha": (6.06, 2.81), "Dongsha": (7.01, 2.03), "Nansha": (3.62, 3.57)}
# p.9, Fig. 3 caption: global median annual-bleaching year
MEDIAN = {"2.6": 2046, "4.5": 2047, "8.5": 2040}
# Fig. 3a-c (my reading): Xisha and Dongsha cells are green "+16 yr" in all
# three RCPs, i.e. annual bleaching no earlier than median + 16 (open-ended).
EARLIEST = {r: MEDIAN[r] + 16 for r in MEDIAN}
# Fig. 5 (p.11) reef-slope panels, my reading of bin colours, (lo, hi) in cm.
# Legend bins: (-40,-20], (-20,0), 0, (0,20], (20,40], (40,60] ...
FIG5 = {
    ("2.6", "min", "Xisha"): (-40, -20), ("2.6", "min", "Dongsha"): (-40, -20),
    ("4.5", "min", "Xisha"): (-20, 0), ("4.5", "min", "Dongsha"): (-40, -20),
    ("8.5", "min", "Xisha"): (0, 20), ("8.5", "min", "Dongsha"): (0, 20),
    ("2.6", "max", "Xisha"): (0, 20), ("2.6", "max", "Dongsha"): (-20, 0),
    ("4.5", "max", "Xisha"): (0, 20), ("4.5", "max", "Dongsha"): (0, 20),
    # 2x2 cells, two (0,20] two (20,40]; merged here, so "in" = fits yellow only
    ("8.5", "max", "Xisha"): (0, 40),
    ("8.5", "max", "Dongsha"): (0, 20),
}
PANEL = {("2.6", "min"): "5a", ("4.5", "min"): "5b", ("8.5", "min"): "5c",
         ("2.6", "max"): "5j", ("4.5", "max"): "5k", ("8.5", "max"): "5l"}


def H(slr_cm, rate_mm, year_bleach):
    """Eq. (1)-(2): H = SLR - (Y - 2014) * Ga * 0.1, Y capped at 2100."""
    return slr_cm - (min(year_bleach, 2100) - 2014) * rate_mm * 0.1


def overlaps(a, b):
    return max(a[0], b[0]) < min(a[1], b[1])


print("== C1/C2 control: totals = AR5 end + dynamic end; rate = total/95 yr")
for r in AR5:
    for k, i in (("min", 0), ("max", 1)):
        s = AR5[r][i] + DYN[r][i]
        print(f"RCP{r} {k}: sum {s:5.1f} printed {TOT[(r, k)]:5.1f} | "
              f"total/95 = {TOT[(r, k)] / 9.5:5.3f} printed {RATE[(r, k)]}")

print("\n== H range for reef slopes; Y from EARLIEST (Fig.3) to 2100 (no bleaching)")
print("   T: SLR = printed total; R: SLR = rate x 86 yr")
hits = {"T": 0, "R": 0}
for (r, k), p in PANEL.items():
    for isl in ("Xisha", "Dongsha"):
        g = SLOPE[isl][0]
        fig = FIG5[(r, k, isl)]
        line = f"Fig {p} RCP{r} {k:3s} {isl:7s} fig{fig}:"
        for tag, slr in (("T", TOT[(r, k)]), ("R", RATE[(r, k)] * 8.6)):
            lo, hi = H(slr, g, 2100), H(slr, g, EARLIEST[r])
            nb_ok = fig[0] < lo <= fig[1]
            rng_ok = overlaps((lo, hi), fig)
            hits[tag] += nb_ok
            line += (f"  {tag}: no-bleach {lo:6.1f} [{'in' if nb_ok else 'OUT'}],"
                     f" range {lo:6.1f}..{hi:6.1f} [{'overlap' if rng_ok else 'NO'}]")
        print(line)
print(f"no-bleaching H inside Fig.5 bin: T {hits['T']}/12, R {hits['R']}/12")

print("\n== Sec.5 claim: Xisha reef slope depth increase (0,40] in min SLR RCP2.6/4.5")
for r in ("2.6", "4.5"):
    for tag, slr in (("T", TOT[(r, 'min')]), ("R", RATE[(r, 'min')] * 8.6)):
        g = SLOPE["Xisha"][0]
        lo, hi = H(slr, g, 2100), H(slr, g, EARLIEST[r])
        need = 2014 + slr / (g * 0.1)
        print(f"RCP{r} {tag}: H in [{lo:6.1f}, {hi:6.1f}] (bleach year >= {EARLIEST[r]});"
              f" H>0 needs bleaching before {need:7.1f}; Fig.5 bin {FIG5[(r, 'min', 'Xisha')]}")

print("\n== C7: RCP8.5 min SLR, H>0 needs bleaching before 2014 + SLR/(Ga*0.1)")
for isl in ("Xisha", "Dongsha"):
    g = SLOPE[isl][0]
    print(f"{isl:7s}: T {2014 + TOT[('8.5', 'min')] / (g * 0.1):7.1f}  "
          f"R {2014 + RATE[('8.5', 'min')] * 8.6 / (g * 0.1):7.1f}  (Fig.3c: >= {EARLIEST['8.5']})")

print("\n== Pair test, same RCP and cell: H(max) - H(min) = SLRmax - SLRmin,")
print("   independent of bleaching year and accretion rate; must fit Fig.5 bins")
for r in AR5:
    pmin, pmax = PANEL[(r, "min")], PANEL[(r, "max")]
    for isl in ("Xisha", "Dongsha"):
        a, b = FIG5[(r, "min", isl)], FIG5[(r, "max", isl)]
        if (r, isl) == ("8.5", "Xisha"):
            b = (0, 20)  # the two cyan cells of 5l (cyan in 5c too)
        lo, hi = b[0] - a[1], b[1] - a[0]  # allowed open interval
        line = f"RCP{r} {isl:7s} {pmin}{a} {pmax}{b}: allowed ({lo}, {hi})"
        for tag, d in (("T", TOT[(r, "max")] - TOT[(r, "min")]),
                       ("R", (RATE[(r, "max")] - RATE[(r, "min")]) * 8.6)):
            line += f"  {tag} {d:5.1f} [{'ok' if lo < d < hi else 'FAIL'}]"
        print(line)

print("\n== Sensitivity: Xisha rate mean +/- 1 sd, no bleaching, printed totals")
for r in ("2.6", "4.5"):
    m, sd = SLOPE["Xisha"]
    print(f"RCP{r} min: " + ", ".join(
        f"rate {g:4.2f} -> H {H(TOT[(r, 'min')], g, 2100):6.1f}" for g in (m - sd, m, m + sd)))

print("\n== Nansha reef slope, no bleaching (Fig.5a,b show (-20,0) and (0,20]/(20,40])")
for r in ("2.6", "4.5"):
    print(f"RCP{r} min: T {H(TOT[(r, 'min')], 3.62, 2100):5.1f}  "
          f"R {H(RATE[(r, 'min')] * 8.6, 3.62, 2100):5.1f}")
