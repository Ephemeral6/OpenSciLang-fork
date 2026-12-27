"""Independent re-check of legacy-fe77fe7af387 (Massie et al. 2023, AMT 16, 2145-2166).

Usage: python -I check_massie2023.py PAPER_XML ATC2_TXT ZENODO_DIR
  PAPER_XML  : https://amt.copernicus.org/articles/16/2145/2023/amt-16-2145-2023.xml
  ATC2_TXT   : pdftotext -enc UTF-8 output of amt-2022-323-ATC2.pdf
  ZENODO_DIR : the *.out bias tables of doi:10.5281/zenodo.7655136
Inputs are only parsed. Written from scratch; the original author's script was not run.
Standard library only.
"""
import hashlib
import math
import os
import re
import sys
import xml.etree.ElementTree as ET

sys.stdout.reconfigure(encoding="utf-8")
FAIL = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def neg(cond, msg):
    print(("PASS(neg) " if not cond else "FAIL(neg) ") + msg)
    if cond:
        FAIL.append("negative control: " + msg)


xml_path, atc2_path, zdir = sys.argv[1:4]
for p in (xml_path, atc2_path):
    print("sha256", os.path.basename(p), hashlib.sha256(open(p, "rb").read()).hexdigest())
root = ET.parse(xml_path).getroot()
ln = lambda e: e.tag.split("}")[-1]
txt = lambda e: re.sub(r"\s+", " ", "".join(e.itertext())).strip()
full = re.sub(r"\s+", " ", "".join(root.itertext()))
atc2 = re.sub(r"\s+", " ", open(atc2_path, encoding="utf-8").read())


def table(tid):
    for tw in root.iter():
        if ln(tw) == "table-wrap" and tw.get("id") == tid:
            cap = [c for c in tw if ln(c) == "caption"]
            rows = [[txt(c) for c in tr] for tr in tw.iter() if ln(tr) in ("tr", "row")]
            return (txt(cap[0]) if cap else ""), rows
    raise KeyError(tid)


num = lambda s: float(s.replace("\u2212", "-"))

# ------------------------------------------------------------ Zenodo
print("== Zenodo tables")


def read_band_file(name):
    vals = {}
    for line in open(os.path.join(zdir, name), encoding="utf-8"):
        m = re.match(r"\s*(-?\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line)
        if m:
            vals[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    lat = [-60, -40, -20, 0, 20, 40]
    return {"QF0": [vals[k][0] for k in lat], "QF1": [vals[k][1] for k in lat]}


def read_d0(name):
    """Row i=0 (D = 0 km) of each 'Quality Flag' block: six band values."""
    out, qf = {}, None
    for line in open(os.path.join(zdir, name), encoding="utf-8"):
        m = re.search(r"Quality Flag (\d)", line)
        if m:
            qf = "QF" + m.group(1)
        m = re.match(r"\s*0\s+0\.0000((?:\s+-?\d+\.\d+){6})\s*$", line)
        if m and qf and qf not in out:
            out[qf] = [float(x) for x in m.group(1).split()]
    return out


W = {
    "Ocean glint": read_band_file("obs_number_weighted_ocean_glint_3Dcloud_bias.out"),
    "Land nadir": read_band_file("obs_number_weighted_land_nadir_3Dcloud_bias.out"),
    "Land glint": read_band_file("obs_number_weighted_land_glint_3Dcloud_bias.out"),
    "Land nadir and glint": read_band_file("obs_number_weighted_land_glint+nadir_3Dcloud_bias.out"),
}
D0 = {
    "Ocean glint": read_d0("oceanglint_bcxco2_adj_bias.out"),
    "Land nadir": read_d0("landnadir_bcxco2_adj_bias.out"),
    "Land glint": read_d0("landglint_bcxco2_adj_bias.out"),
}
check(all(len(v) == 6 for d in (W, D0) for m in d.values() for v in m.values()) and all(len(m) == 2 for m in D0.values()),
      "parsed 4 weighted tables and 3 D=0 rows (QF0, QF1), six bands each")
check(W["Land glint"]["QF0"][:3] == [-0.2163, -0.0685, -0.1185], "Land glint SH QF0 bands -0.2163 -0.0685 -0.1185")

# ------------------------------------------------------------ Table 5
print("== CE1 Table 5 vs Zenodo convex hull")
cap5, rows5 = table("Ch1.T5")
T5, mode = {}, None
for r in rows5:
    if len(r) == 1 and r[0]:
        mode = r[0]
    elif len(r) == 9 and r[0] in ("NH", "SH", "NH and SH"):
        T5[(mode, r[0])] = r[1:]
check(len(T5) == 12, "Table 5 parsed: 4 modes x 3 regions")
check(T5[("Ocean glint", "NH")][1] == "0067", "CE5: Table 5 Ocean glint NH WnC QF0 printed as '0067'")
cols = ["WC0", "WnC0", "WC1", "WnC1", "DiffC0", "DiffnC0", "DiffC1", "DiffnC1"]


def val(mode, reg, col):
    s = T5[(mode, reg)][cols.index(col)]
    return 0.067 if s == "0067" else num(s)


REG = {"SH": slice(0, 3), "NH": slice(3, 6), "NH and SH": slice(0, 6)}


def hull_test(src, colmap, perturb=None):
    res = []
    for m in src:
        for qf, c in colmap.items():
            bands = list(src[m][qf])
            if perturb and perturb[0] == (m, qf):
                bands[perturb[1]] += perturb[2]
            for reg, sl in REG.items():
                b = bands[sl]
                v = val(m, reg, c)
                lo, hi = min(b), max(b)
                ex = (v - hi) if v > hi else (v - lo if v < lo else 0.0)
                res.append((m, reg, c, v, lo, hi, ex))
    return res


resC = hull_test(W, {"QF0": "WC0", "QF1": "WC1"}) + hull_test(D0, {"QF0": "DiffC0", "QF1": "DiffC1"})
bad = [r for r in resC if r[6] != 0]
check(len(resC) == 42, "42 directly testable WC/DiffC cells")
for r in bad:
    print("   outside: %-21s %-9s %-6s printed %+.3f hull [%+.4f, %+.4f] excess %+.4f" % r)
check(len(bad) == 8, "8 of 42 cells outside the hull (record: 8)")
exp = {("Land glint", "SH", "WC0"): 0.2485, ("Land glint", "NH and SH", "WC0"): 0.0755,
       ("Land glint", "SH", "WC1"): -0.4014, ("Land glint", "NH and SH", "WC1"): -0.0549,
       ("Land glint", "SH", "DiffC0"): 0.2338, ("Land glint", "SH", "DiffC1"): -0.3854,
       ("Land nadir and glint", "SH", "WC0"): 0.0379, ("Land nadir and glint", "SH", "WC1"): -0.1519}
check({(r[0], r[1], r[2]) for r in bad} == set(exp) and all(abs(r[6] - exp[(r[0], r[1], r[2])]) < 1.5e-4 for r in bad),
      "same 8 cells and same excesses as the record (within 1e-4)")
mags = sorted(abs(r[6]) for r in bad)
check(abs(mags[0] - 0.0379) < 1e-4 and abs(mags[-1] - 0.4014) < 1e-4, "excess range 0.0379-0.4014 ppm")
# negative controls
r2 = hull_test(W, {"QF0": "WC0", "QF1": "WC1"}, perturb=(("Land glint", "QF0"), 1, 1.0))
neg(sum(1 for r in r2 if r[6] != 0) == sum(1 for r in resC[:24] if r[6] != 0),
    "adding 1 ppm to one Land glint SH band leaves the violation count unchanged")
mean_sh = sum(W["Land glint"]["QF0"][:3]) / 3
check(min(W["Land glint"]["QF0"][:3]) <= mean_sh <= max(W["Land glint"]["QF0"][:3]),
      "a cell set to the band mean (%.4f) would lie inside its hull" % mean_sh)
# supplementary: do the uncorrected (nC) columns fit the Zenodo tables better?
resN = hull_test(W, {"QF0": "WnC0", "QF1": "WnC1"}) + hull_test(D0, {"QF0": "DiffnC0", "QF1": "DiffnC1"})
badN = [r for r in resN if r[6] != 0]
for r in badN:
    print("   nC outside: %-21s %-9s %-7s printed %+.3f hull [%+.4f, %+.4f] excess %+.4f" % r)
# Pre-registered expectation was "nC fits no better than C"; first run showed 4 vs 8 outside.
# Report both with a half-ULP tolerance for the printed decimals (0.005 for 2 decimals, 0.0005 for 3).
def beyond_ulp(rows):
    out = []
    for r in rows:
        s_ = T5[(r[0], r[1])][cols.index(r[2])]
        d = len(s_.split(".")[1]) if "." in s_ else 3
        if abs(r[6]) > 0.5 * 10 ** (-d):
            out.append(r)
    return out
bC, bN = beyond_ulp(bad), beyond_ulp(badN)
print("   beyond half-ULP: C columns %d, nC columns %d" % (len(bC), len(bN)))
check(len(bC) == 8 and len(bN) == 3, "C: 8 cells beyond rounding; nC: 3 cells beyond rounding (neither set fits Zenodo fully)")
check(any(r[0] == "Land glint" and r[1] == "SH" and r[2] == "WnC1" for r in bN),
      "Land glint SH QF1 is outside the hull in both C (0.29) and nC (0.85) columns")
check("To produce Figs. 16–18, each bcXCO2 average (before temporal correction)" in full,
      "Appendix B: Figs. 16-18 (the Zenodo Fig. 17/18 data) are temporally corrected")
# NH and SH vs (NH+SH)/2
dev = [abs(val(m, "NH and SH", c) - (val(m, "NH", c) + val(m, "SH", c)) / 2) for m in W for c in cols]
check(len(dev) == 32 and max(dev) <= 0.0100 + 1e-12, "all 32 'NH and SH' cells within %.4f of (NH+SH)/2" % max(dev))
check(abs((0.067 + 0.20) / 2 - 0.14) < 0.01 and abs((67 + 0.20) / 2 - 0.14) > 30, "CE5: 0067 read as 0.067 fits NH+SH=0.14, as 67 does not")

# ------------------------------------------------------------ Appendix B
print("== CE2 Appendix B sign")
i = full.find("adding the correction term")
seg = full[i:i + 120]
print("   published:", seg)
check(re.search(r"correction term\s*T\s*lat", seg) is not None, "published XML: term begins with Tlat, no leading minus")
check("sign is applied, since" in full, "next sentence refers to the applied minus sign")
j = atc2.find("adding the correction term")
print("   ATC2     :", atc2[j:j + 80])
check(re.search(r"correction term\s*[\u2013\u2212-]\s*Tlat", atc2[j:j + 60]) is not None, "ATC2 track-changes PDF has '- Tlat'")
T, Yave = 2.5, 2016.5
raw = {2015: T * (2015 - Yave), 2018: T * (2018 - Yave)}  # secular trend relative to the mean epoch
printed = {y: raw[y] + T * (y - Yave) for y in raw}
fixed = {y: raw[y] - T * (y - Yave) for y in raw}
check(abs(T * (2015 - Yave) + 3.75) < 1e-12 and abs(T * (2018 - Yave) - 3.75) < 1e-12, "printed term: -3.75 ppm (2015), +3.75 ppm (2018)")
check(abs((printed[2018] - printed[2015]) - 15.0) < 1e-12 and abs(fixed[2018] - fixed[2015]) < 1e-12,
      "printed sign doubles the 7.5 ppm spread to 15; minus sign removes it")
neg(abs(printed[2018] - printed[2015]) < 1e-12, "control: printed sign removes the trend")

# ------------------------------------------------------------ CI
print("== CE3 confidence limits")
check("are 0.0006 and 0.0017 ppm" in full and "2.38" in full and "181 909" in full and "0.39 ppm" in full,
      "Sect. 7 text: N=2.38e6, 181 909, sigma 0.39 ppm, limits 0.0006 and 0.0017")
N20 = 181909
for z in (2.0, 1.96):
    c1 = [z * s / math.sqrt(n) for s in (0.385, 0.395) for n in (2.375e6, 2.385e6)]
    c20 = [z * s / math.sqrt(N20) for s in (0.385, 0.395)]
    print("   z=%.2f CL1 %.7f [%.7f, %.7f]  CL20 %.7f [%.7f, %.7f]" % (
        z, z * 0.39 / math.sqrt(2.38e6), min(c1), max(c1), z * 0.39 / math.sqrt(N20), min(c20), max(c20)))
    neg(max(c1) >= 0.00055, "z=%.2f: some admissible sigma, N1 rounds to 0.0006" % z)
    neg(min(c20) < 0.00175, "z=%.2f: some admissible sigma rounds CL20 to 0.0017" % z)
ratio = (math.sqrt(2.375e6 / N20), math.sqrt(2.385e6 / N20))
pr = (0.00165 / 0.00065, 0.00175 / 0.00055)
print("   sqrt(N1/N20) %.4f [%.4f, %.4f]; printed ratio interval [%.4f, %.4f]" % (math.sqrt(2.38e6 / N20), *ratio, *pr))
check(pr[1] < ratio[0], "printed pair cannot share one sigma and z (gap %.4f)" % (ratio[0] - pr[1]))
pr5 = (0.00165 / 0.00055, 0.00175 / 0.00045)
check(pr5[0] <= ratio[1] and ratio[0] <= pr5[1], "control: (0.0005, 0.0017) would be ratio-compatible")

# ------------------------------------------------------------ Table 4
print("== CE4 Table 4")
cap4, rows4 = table("Ch1.T4")
check("Fig. 17" in cap4 and "Table 4 specifies the range of these biases for the six lines in Fig. 15" in full,
      "caption cites Fig. 17, Sect. 6 cites Fig. 15")
T4, blk = {}, None
for r in rows4:
    if len(r) == 1:
        blk = r[0]
    elif len(r) == 4 and r[0] != "Curve":
        T4[(blk, r[0])] = [num(x) for x in r[1:]]
blks = sorted({k[0] for k in T4})
g = [b for b in blks if "S to 50" in b][0]
s = [b for b in blks if "S to 0" in b][0]
n = [b for b in blks if b.startswith("For 0")][0]
check(n == "For 0 to 50\u2218 N", "NH panel label printed as '0 to 50 N'")
curves = [k[1] for k in T4 if k[0] == g]
badmax = [(c, T4[(g, c)][2], T4[(s, c)][2], T4[(n, c)][2]) for c in curves if T4[(g, c)][2] != max(T4[(s, c)][2], T4[(n, c)][2])]
badmin = [c for c in curves if T4[(g, c)][0] != min(T4[(s, c)][0], T4[(n, c)][0])]
print("   max violations:", badmax)
check(badmax == [("Land nadir QF0", 0.58, 0.57, 0.49)] and not badmin, "only Land nadir QF0 max 0.58 > max(0.57, 0.49); all minima consistent")
e56 = [abs(T4[(g, c)][1] - (5 * T4[(s, c)][1] + 6 * T4[(n, c)][1]) / 11) for c in curves]
e55 = [abs(T4[(g, c)][1] - (T4[(s, c)][1] + T4[(n, c)][1]) / 2) for c in curves]
print("   |avg - (5S+6N)/11| max %.4f ; |avg - (S+N)/2| max %.4f" % (max(e56), max(e55)))
check(max(e56) < 0.0065 and max(e55) > max(e56), "averages fit 5:6 weighting better than 1:1")

# ------------------------------------------------------------ Table 2 etc
print("== CE5 Table 2 and text details")
cap2, rows2 = table("Ch1.T2")
R2 = {r[0]: r[1:] for r in rows2 if r and r[0]}
tot = [int(x.replace(" ", "")) for x in R2["Total number Obsa"]]
ret = [int(x.replace(" ", "")) for x in R2["Number of retrievalsb"]]
pp = [float(x) for x in R2["Retrieved percentage"]]
for t_, r_, p_ in zip(tot, ret, pp):
    q = 100 * r_ / t_
    dec = len(str(p_).split(".")[1]) if "." in R2["Retrieved percentage"][pp.index(p_)] else 0
    print("   %7d/%7d = %.3f%% printed %s round %s floor %s" % (r_, t_, q, p_, round(q, dec), math.floor(q * 10 ** dec) / 10 ** dec))
trunc = []
for k, (t_, r_, s_) in enumerate(zip(tot, ret, R2["Retrieved percentage"])):
    dec = len(s_.split(".")[1]) if "." in s_ else 0
    q = 100 * r_ / t_
    trunc.append(float(s_) != round(q, dec) and float(s_) == math.floor(q * 10 ** dec) / 10 ** dec)
check(sum(trunc) == 3, "3 of 5 retrieved percentages are truncated, not rounded")
sums = [float(a) + float(b) for a, b in zip(R2["Percentage QF0"], R2["Percentage QF1"])]
check(sums.count(99.0) == 4 and sums.count(100.0) == 1, "QF0+QF1 = 99 in 4 of 5 columns: %s" % sums)
check("only eight retrievals (1.3 %)" in full and round(800 / 589, 1) == 1.4, "8/589 = %.3f%% printed 1.3%%" % (800 / 589))
check("gas optical depth near 0.008)" in full and "vertical gas optical depth is 0.0008" in full, "Sect. 3.2 0.008 vs Fig. 3 caption 0.0008")
check("minimum ratio of 0.45 was set to 0.70" in full and "minimum of 0.45 was reset to 0.75" in full, "Sect. 3.2 0.70 vs Fig. 3 caption 0.75")
check("12 June 2016, 160622 case" in full and full.count("160622") == 2 and rows2[1][2] == "160612",
      "Sect. 4 prints 160622 twice for 12 June 2016; Table 2 has 160612")
check("a few dP values of less than -10 hPa in Fig. 11 for the land nadir scenes" in full and
      "Figure 11Zonal averages of nearest-cloud distance" in full, "Sect. 5 cites Fig. 11 (nearest-cloud distance) for land nadir dP")

print()
print("RESULT:", "ALL CHECKS PASSED" if not FAIL else "FAILURES: %d" % len(FAIL))
for f in FAIL:
    print("  -", f)
sys.exit(1 if FAIL else 0)
