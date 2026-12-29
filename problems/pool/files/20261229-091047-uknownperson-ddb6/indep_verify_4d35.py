"""Independent self-contained verification script for pool/legacy-4d351d70de39.
Data rows extracted directly from the publisher JATS XML of Wu et al. (2021),
Front. Chem. 9:762896, doi:10.3389/fchem.2021.762896 (Table T1, 73 data rows total;
42 rows missing at least one of S, sigma, PF; 31 rows embedded below including row 57 '--58').
Does NOT execute or import any author script.
"""
from fractions import Fraction as F
import math, sys

print(f"Environment: Python {sys.version.split()[0]}")

uV = F(1, 10**6)
S_per_cm = F(100)
uW = F(1, 10**6)
k_PF = (uV**2 * S_per_cm) / uW
print(f"\n=== 1. UNIT CONVERSION ===")
print(f"k_PF = ((1e-6 V/K)^2 * (100 S/m)) / (1e-6 W/m/K^2) = {k_PF} (= {float(k_PF)})")
assert k_PF == F(1, 10**4)

TOTAL_ROWS = 73
MISSING_ROWS = 42
COMPLETE_ROWS = [(1, '285', '12.5', '1', '280', '0.09', 'RT'),
 (2, '285', '43.7', '1', '82', '0.03', 'RT'),
 (4, '524', '0.14', '', '3.9', '', '296'),
 (6, '119', '78.7', '', '111.5', '', 'RT'),
 (7, '-65', '833.3', '', '352', '', 'RT'),
 (13, '-67', '1204.8', '', '540', '', 'RT'),
 (14, '63', '179.5', '', '70', '', 'RT'),
 (15, '53', '1690', '', '476.3', '', 'RT'),
 (16, '230', '54.3', '', '287', '', 'RT'),
 (22, '-58.3', '1036', '', '352.2', '', 'RT'),
 (26, '-92', '95.0', '', '80.4', '', 'RT'),
 (27, '-59.8', '1408.5', '', '506', '', 'RT'),
 (28, '485.4', '210.5', '', '4960', '', 'RT'),
 (29, '-72', '851.1', '', '440', '', '380'),
 (32, '-140', '600', '', '1247', '', 'RT'),
 (38, '-88', '142', '', '110.0', '', 'RT'),
 (39, '-90', '512.8', '', '500', '', 'RT'),
 (45, '-81', '520', '', '340', '0.16', 'RT'),
 (47, '-81.9', '526.3', '', '354', '', 'RT'),
 (48, '71', '390', '', '195.8', '', '300'),
 (49, '-59.5', '1587.3', '', '559', '', 'RT'),
 (50, '441.2', '281.7', '', '5480', '', 'RT'),
 (51, '-29', '4033', '', '340', '0.28', 'RT'),
 (52, '-200', '400', '', '1600', '', 'RT'),
 (54, '-146', '691', '', '1473', '', 'RT'),
 (55, '-32', '1247', '0.46', '130', '0.08', 'RT'),
 (57, '--58', '670', '', '225', '0.056', '300'),
 (60, '-72.3', '1408', '', '732', '', 'RT'),
 (61, '150', '100', '', '230', '', 'RT'),
 (63, '20', '1309', '', '52.57', '', 'RT'),
 (70, '161', '280', '', '726', '', 'RT')]

print(f"\n=== 2. TABLE 1 EXACT RATIONAL AUDIT (73 data rows) ===")
passed = []
failed = []
anomalous = []
for i, s_c, sig_c, kap_c, pf_c, zt_c, temp_c in COMPLETE_ROWS:
    try:
        sf, sigf, pff = F(s_c), F(sig_c), F(pf_c)
    except Exception:
        anomalous.append((i, s_c, sig_c, pf_c, zt_c, temp_c))
        continue
    pf_calc = sf * sf * sigf * k_PF
    ratio = pff / pf_calc
    err = abs(ratio - 1)
    if err <= F(11, 500):
        passed.append((i, ratio, err))
    else:
        failed.append((i, s_c, sig_c, pf_c, pf_calc, ratio, err, temp_c))

n_parse = len(passed) + len(failed)
print(f"Total={TOTAL_ROWS}, Missing={MISSING_ROWS}, Anomalous={len(anomalous)}, Parseable={n_parse}")
print(f"Passed |PF_rep/PF_calc - 1| <= 11/500 (0.022): {len(passed)} / {n_parse}")
print(f"Failed (> 0.022): {[x[0] for x in failed]}")
for i, s_c, sig_c, pf_c, pf_calc, ratio, err, temp_c in failed:
    print(f"  Row {i:2d}: S={s_c}, sig={sig_c}, PF_rep={pf_c}, PF_calc={float(pf_calc):.4f}, ratio={ratio} ({float(ratio):.6f}), err={float(err):.6f}, T={temp_c}")

for i, s_c, sig_c, pf_c, zt_c, temp_c in anomalous:
    print(f"  Anomalous Row {i}: S={s_c}, sig={sig_c}, PF_rep={pf_c}, ZT={zt_c}, T={temp_c}")
    if i == 57:
        pf_calc = F(58)**2 * F(sig_c) * k_PF
        ratio = F(pf_c) / pf_calc
        err = abs(ratio - 1)
        ok = err <= F(11, 500)
        print(f"    Repaired |S|=58: PF_calc={float(pf_calc):.4f}, ratio={ratio} ({float(ratio):.6f}), err={float(err):.6f}, pass={ok}")
        print(f"    Adjusted count: {len(passed) + int(ok)} / {n_parse + 1}")

print("\n=== 3. ABAD 2015 TEXT vs TABLE 1 ===")
for label, rho_uOhm_m in [("no SLS (text)", 229), ("with SLS (text)", 798)]:
    sig_S_cm = F(10**4, rho_uOhm_m)
    pf_val = F(285)**2 * sig_S_cm * k_PF
    print(f"  {label}: rho={rho_uOhm_m} uOhm*m -> sigma={float(sig_S_cm):.3f} S/cm, PF(S=285)={float(pf_val):.2f} uW/(m K^2)")
for label, pf_t, sig_t in [
    ("text no SLS PF=280, sig=43.7", 280, "43.7"),
    ("text with SLS PF=82, sig=12.5", 82, "12.5"),
    ("table r1 PF=280, sig=12.5", 280, "12.5"),
    ("table r2 PF=82, sig=43.7", 82, "43.7"),
]:
    S2 = F(pf_t) / (F(sig_t) * k_PF)
    print(f"  implied |S| ({label}) = {math.sqrt(float(S2)):.2f} uV/K")

print("\n=== 4. CHEN 2010 & ZT SPOT CHECKS ===")
for S, T, ZT in [("-65", 300, "0.45"), ("-70", 300, "0.45"), ("-75", 350, "0.9")]:
    sig_S_m = F(ZT) * F("0.75") / ((F(S) * uV)**2 * T)
    print(f"  Chen2010 S={S}, T={T}, ZT={ZT} -> sigma={float(sig_S_m/100):.1f} S/cm")
for label, S, sig, kap, PF, ZT, Ts in [
    ("Kulsi2016", "-32", "1247", "0.46", "130", "0.08", [300, 293]),
    ("Jiang2014", "16", "402.5", "0.17", None, "0.017", [300, 293]),
    ("Li2015", "143", "480", "0.28", None, "1.14", [330]),
]:
    pfc = F(S)**2 * F(sig) * k_PF
    parts = [f"PF_calc={float(pfc):.2f}"]
    if PF: parts.append(f"PF_rep={PF}")
    for Tk in Ts:
        parts.append(f"ZT(S,sig,T={Tk})={float(pfc*uW*Tk/F(kap)):.4f}")
        if PF: parts.append(f"ZT(PFrep,T={Tk})={float(F(PF)*uW*Tk/F(kap)):.4f}")
    parts.append(f"ZT_rep={ZT}")
    print(f"  {label}: " + " | ".join(parts))

print("\n=== 5. EQ. (2) EFFICIENCY COMPARISON (TH=350 K, TC=300 K) ===")
def eta_std(TH, TC, ZT):
    r = math.sqrt(1 + ZT)
    return (TH - TC) / TH * (r - 1) / (r + TC / TH)
def eta_printed(TH, TC, ZT):
    r = math.sqrt(1 + ZT)
    return (TH - TC) / TH * (r - 1) / (r + TH / TC)
for lab, z in [("ZT(300K)=0.45", 0.45), ("ZT(350K)=0.9", 0.9), ("mean ZT=0.675", 0.675)]:
    print(f"  {lab:16s}: std(TC/TH)={eta_std(350,300,z):.5f}  printed(TH/TC)={eta_printed(350,300,z):.5f}")
print(f"  Carnot (TH-TC)/TH = {(350-300)/350:.5f}")
print(f"  ZT=1e9: std(TC/TH)={eta_std(350,300,1e9):.6f}, printed(TH/TC)={eta_printed(350,300,1e9):.6f}")
