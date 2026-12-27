"""Independent check of the sea-level-rise inputs and derived statements in
Zuo et al., Remote Sens. 2021, 13, 2626 (doi:10.3390/rs13132626), publisher PDF.
All inputs are transcribed by hand from the PDF (page numbers in comments).
Run: python check_slr.py            (normal run)
     python check_slr.py --inject   (error-injection run; checks must flag the injected errors)
"""
import sys, copy

P = {
  # p.5, Sec. 2.3.2; AR5 global mean likely range 2081-2100 vs 1986-2005 (cm)
  "ar5": {"RCP2.6": (26, 55), "RCP4.5": (32, 63), "RCP8.5": (45, 82)},
  # p.5, SCS ensemble-mean dynamic SLR (cm), from ref. [25]
  "dyn": {"RCP2.6": (-0.2, 2.1), "RCP4.5": (0.6, 2.6), "RCP8.5": (-0.3, 2.5)},
  # p.5, total SLR (cm)
  "tot": {"RCP2.6": (25.8, 57.1), "RCP4.5": (32.6, 65.6), "RCP8.5": (44.7, 84.5)},
  # p.5, rates (mm/yr) as printed
  "rate": {"RCP2.6": (2.72, 6.01), "RCP4.5": (3.43, 6.91), "RCP8.5": (4.7, 8.89)},
  # p.8 text / Table 3, mean reef accretion rates (mm/yr)
  "acc": {("Xisha", "slope"): 6.06, ("Dongsha", "slope"): 7.01, ("Nansha", "slope"): 3.62,
          ("Xisha", "sparse"): 0.89, ("Dongsha", "sparse"): 1.82, ("Nansha", "sparse"): 0.5,
          ("Xisha", "dense"): 4.67, ("Dongsha", "dense"): 3.90, ("Nansha", "dense"): 4.09},
}
# IPCC AR5 WG1 SPM (final), p.21 Table SPM.2 and p.23 Sec. E.6 (m), read independently
AR5_SPM = {"RCP2.6": (0.26, 0.55), "RCP4.5": (0.32, 0.63), "RCP8.5": (0.45, 0.82)}

fails = []
def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + name + " | " + detail)
    if not ok: fails.append(name)

def run(P):
    S = list(P["ar5"])
    # C0 paper's AR5 numbers vs SPM
    for s in S:
        a = P["ar5"][s]; b = tuple(round(100*x) for x in AR5_SPM[s])
        check(f"C0 AR5 {s}", a == b, f"paper {a} cm, SPM {b} cm")
    # C1 total = AR5 + dynamic, endpoint by endpoint
    for s in S:
        for k, lab in ((0, "min"), (1, "max")):
            v = P["ar5"][s][k] + P["dyn"][s][k]
            check(f"C1 total {s} {lab}", abs(v - P["tot"][s][k]) < 0.05, f"{P['ar5'][s][k]}+{P['dyn'][s][k]}={v:.1f} vs {P['tot'][s][k]}")
    # C2 rate = total / N years; test N = 95 (1995.5 -> 2090.5) and alternatives
    for N in (95, 86, 100, 105):
        ok_all = True; parts = []
        for s in S:
            for k in (0, 1):
                r = P["tot"][s][k] * 10 / N; pr = P["rate"][s][k]
                nd = len(str(pr).split(".")[1])
                ok = round(r, nd) == pr
                ok_all &= ok; parts.append(f"{r:.3f}/{pr}")
        if N == 95:
            check("C2 rate=total/95", ok_all, "; ".join(parts))
        else:
            print(f"INFO alt divisor N={N}: all match={ok_all} ({'; '.join(parts)})")
    for s in S:
        for k in (0, 1):
            print(f"INFO implied years {s} {k}: {P['tot'][s][k]*10/P['rate'][s][k]:.2f}")
    A = P["acc"]; R = P["rate"]
    sparse = [v for (i, z), v in A.items() if z == "sparse"]
    # C3 Sec 3.4 p.9 statements
    check("C3a min RCP2.6 > all sparse", all(R["RCP2.6"][0] > v for v in sparse), f"{R['RCP2.6'][0]} vs {sparse}")
    above = sorted(f"{i} {z}" for (i, z), v in A.items() if v > R["RCP2.6"][1])
    check("C3b max RCP2.6 below only Xisha+Dongsha slope", above == ["Dongsha slope", "Xisha slope"], f"zones faster than {R['RCP2.6'][1]}: {above}; margin Xisha {A[('Xisha','slope')]-R['RCP2.6'][1]:.2f} mm/yr vs sd 2.81")
    check("C3c max RCP8.5 > all zones", all(R["RCP8.5"][1] > v for v in A.values()), f"{R['RCP8.5'][1]} vs max {max(A.values())}")
    # C4 Sec 4.2/4.3 p.13 statements
    slopes = {i: A[(i, "slope")] for i in ("Xisha", "Dongsha", "Nansha")}
    check("C4a all slopes > min RCP2.6 and min RCP4.5", all(v > R["RCP2.6"][0] and v > R["RCP4.5"][0] for v in slopes.values()), f"{slopes} vs {R['RCP2.6'][0]}, {R['RCP4.5'][0]}")
    check("C4b Xisha slope < max RCP4.5 and max RCP8.5", slopes["Xisha"] < R["RCP4.5"][1] and slopes["Xisha"] < R["RCP8.5"][1], f"{slopes['Xisha']} vs {R['RCP4.5'][1]}, {R['RCP8.5'][1]}")
    check("C4c keep-up-first: Xisha slope > max RCP2.6, Dongsha slope > max RCP4.5", slopes["Xisha"] > R["RCP2.6"][1] and slopes["Dongsha"] > R["RCP4.5"][1], f"{slopes['Xisha']}>{R['RCP2.6'][1]}, {slopes['Dongsha']}>{R['RCP4.5'][1]}")
    check("C4d 16.2 cm / 30 yr = 5.4 mm/yr", round(162/30, 1) == 5.4, f"{162/30:.3f} (29 intervals: {162/29:.3f})")
    # C5 Eq.(1)-(2) with no annual bleaching (Yannual -> 2100), slopes, mean rates
    print("INFO Eq.(1)-(2) no bleaching, H = SLR - 86*rate/10 (cm); reading T: SLR = printed total; reading R: SLR = rate*86/10")
    H = {}
    for s in S:
        for k, lab in ((0, "min"), (1, "max")):
            for rd, slr in (("T", P["tot"][s][k]), ("R", R[s][k]*8.6)):
                for i, v in slopes.items():
                    h = slr - 86*v/10; H[(s, lab, rd, i)] = h
                    print(f"INFO   {s} {lab} {rd} {i:7s} SLR={slr:5.1f} Ga={86*v/10:5.1f} H={h:+6.1f}")
    for rd in ("T", "R"):
        ok = all(-40 <= H[(s, "min", rd, i)] < 0 for s in ("RCP2.6", "RCP4.5") for i in ("Xisha", "Dongsha"))
        check(f"C5a Sec3.4 'decrease 0-40 cm' Xisha/Dongsha min RCP2.6/4.5 [{rd}]", ok,
              ", ".join(f"{s} {i} {H[(s,'min',rd,i)]:+.1f}" for s in ("RCP2.6", "RCP4.5") for i in ("Xisha", "Dongsha")))
        ok = all(H[(s, "min", rd, i)] > 0 for s in ("RCP2.6", "RCP4.5") for i in ("Xisha", "Nansha"))
        check(f"C5b Sec5 'increase 0-40 cm' Xisha/Nansha min RCP2.6/4.5, no bleaching [{rd}]", ok,
              ", ".join(f"{s} {i} {H[(s,'min',rd,i)]:+.1f}" for s in ("RCP2.6", "RCP4.5") for i in ("Xisha", "Nansha")))
    # C6 bound: Ga >= 0 => H <= SLR. Compare stated upper ends of ranges.
    stated = [("slopes min RCP2.6/4.5 increase 0-40 (Sec5)", 40, max(P["tot"]["RCP2.6"][0], P["tot"]["RCP4.5"][0])),
              ("Nansha sparse min SLR 0-60 (p.10)", 60, max(P["tot"][s][0] for s in S)),
              ("Nansha sparse max SLR 20-100 (p.10)", 100, max(P["tot"][s][1] for s in S)),
              ("SE Nansha slope max RCP8.5 60-80 (p.9)", 80, P["tot"]["RCP8.5"][1]),
              ("Nansha dense max RCP8.5 60-80 (p.10)", 80, P["tot"]["RCP8.5"][1])]
    for lab, up, bound in stated:
        print(f"INFO C6 {lab}: stated upper {up} cm, model bound H<=SLR<={bound} cm -> {'attainable' if up <= bound else 'NOT attainable (bin label?)'}")
    # C7 Sec3.4 'min RCP8.5: no reef slope decreases' needs annual bleaching before year Y*
    for rd, slr in (("T", P["tot"]["RCP8.5"][0]), ("R", R["RCP8.5"][0]*8.6)):
        for i, v in slopes.items():
            print(f"INFO C7 [{rd}] {i}: no decrease requires annual bleaching year <= {2014 + slr/(v/10):.1f}")
    return fails

if "--inject" in sys.argv:
    tests = []
    Q = copy.deepcopy(P); Q["tot"]["RCP2.6"] = (25.8, 55.1); tests.append(("total typo 57.1->55.1", Q, "C1 total RCP2.6 max"))
    Q = copy.deepcopy(P); Q["rate"]["RCP4.5"] = (3.43, 7.63); tests.append(("rate computed over 86 yr", Q, "C2 rate=total/95"))
    Q = copy.deepcopy(P); Q["acc"][("Nansha", "slope")] = 6.20; tests.append(("Nansha slope 3.62->6.20", Q, "C3b max RCP2.6 below only Xisha+Dongsha slope"))
    Q = copy.deepcopy(P); Q["ar5"]["RCP4.5"] = (32, 62); Q["tot"]["RCP4.5"] = (32.6, 64.6); tests.append(("draft AR5 value 62 cm", Q, "C0 AR5 RCP4.5"))
    detected = 0
    for lab, Q, expect in tests:
        fails.clear()
        import io, contextlib
        with contextlib.redirect_stdout(io.StringIO()):
            f = run(Q)
        hit = expect in f
        detected += hit
        print(f"INJECT {lab}: expected failing check '{expect}' -> {'DETECTED' if hit else 'MISSED'}; all failing: {f}")
    print(f"INJECT summary: {detected}/{len(tests)} detected")
else:
    f = run(P)
    print("FAILING CHECKS:", f)
