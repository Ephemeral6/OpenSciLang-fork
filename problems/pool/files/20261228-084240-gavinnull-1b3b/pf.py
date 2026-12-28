"""Recompute PF = S^2 * sigma for Wu et al. 2021 (Front. Chem. 9:762896) Table 1.
Input: tables.txt produced by `python ext.py article.html > tables.txt` (one row per line, cells separated by '|').
Usage: python pf.py tables.txt
Units: S in uV/K, sigma in S/cm, PF reported in uW/(m K^2).
PF[uW m^-1 K^-2] = S[uV/K]^2 * sigma[S/cm] * 1e-4, since (1e-6 V/K)^2 * 1e2 S/m = 1e-10 W/(m K^2) = 1e-4 uW/(m K^2).
"""
import sys
from fractions import Fraction

# exact unit factor check
f = Fraction(1, 10**6) ** 2 * 100 / Fraction(1, 10**6)
assert f == Fraction(1, 10**4), f

TOL = 0.022
lines = open(sys.argv[1], encoding="utf8").read().split("=====")[0].splitlines()
hdr = [i for i, l in enumerate(lines) if l.startswith("Ref |")][0]
rows = lines[hdr + 1:]


def num(x):
    x = x.strip().replace(",", "").replace("−", "-")
    if "±" in x:
        x = x.split("±")[0]
    return float(x)


ref = ""
out = []
for l in rows:
    c = [x.strip() for x in l.split("|")][:-1]  # each row ends with a trailing '|'
    if len(c) == 12:
        if c[0]:
            ref = c[0]
        c = c[1:]
    elif len(c) == 11:
        pass
    else:
        print("SKIP-shape", len(c), l)
        continue
    mat, S, sig, kap, PF, ZT = c[0], c[5], c[6], c[7], c[8], c[9]
    if not (S and sig and PF):
        continue
    try:
        s, g, p = num(S), num(sig), num(PF)
        parse = "ok"
    except ValueError:
        print("UNPARSEABLE:", ref, mat, repr(S), repr(sig), repr(PF))
        continue
    calc = s * s * g * 1e-4
    r = p / calc - 1
    out.append((ref, mat, S, sig, PF, calc, r))

n = len(out)
ok = sum(abs(r) <= TOL for *_, r in out)
for ref, mat, S, sig, PF, calc, r in out:
    flag = "PASS" if abs(r) <= TOL else "FAIL"
    print(f"{flag} {ref:32s} {mat:22s} S={S:>8s} sig={sig:>8s} PF_rep={PF:>7s} PF_calc={calc:9.2f} rel={r:+.4f}")
print(f"complete parseable rows: {n}; pass |PF_rep/PF_calc-1|<={TOL}: {ok}")
# Manzano 2016 '−-58' repaired as |S|=58
s, g, p = 58.0, 670.0, 225.0
calc = s * s * g * 1e-4
r = p / calc - 1
print(f"Manzano 2016 with |S|=58: PF_calc={calc:.3f} rel={r:+.4f} -> {'PASS' if abs(r)<=TOL else 'FAIL'}; totals {ok + (abs(r)<=TOL)}/{n+1}")
# Abad 2015 swapped PF pairing
for S_, g_, p_ in [(285, 12.5, 82), (285, 43.7, 280)]:
    c_ = S_ * S_ * g_ * 1e-4
    print(f"Abad swapped: S={S_} sig={g_} PF={p_} calc={c_:.2f} rel={p_/c_-1:+.4f}")
print("data rows:", len([l for l in rows if l.strip()]), "; rows lacking S, sigma or PF:",
      len([l for l in rows if l.strip()]) - n - 1)
# Negative control: wrong factor 1e-2 instead of 1e-4
neg = sum(abs(float(PF.replace(',', '')) / (calc_ * 100) - 1) <= TOL for _, _, _, _, PF, calc_, _ in out)
print("negative control (factor 1e-2 instead of 1e-4) passes:", neg)
# Abad text: resistivity -> sigma, implied |S| for each pairing
for rho in (229, 798):
    print(f"Abad rho={rho} uOhm m -> sigma={1/(rho*1e-6)/100:.3f} S/cm")
for lab, p_, g_ in (("text noSLS", 280, 43.7), ("text SLS", 82, 12.5), ("table r1", 280, 12.5), ("table r2", 82, 43.7)):
    print(f"Abad implied |S| {lab}: {(p_/(g_*1e-4))**0.5:.2f} uV/K")
for p_, k_ in ((280, 1), (82, 1)):
    print(f"Abad ZT from PF_rep={p_}, kappa={k_}, T=300: {p_*1e-6*300/k_:.4f}")
# ZT = S^2 sigma T / kappa for rows with kappa
for lab, S_, g_, k_, T_, z_ in (("Kulsi2016", -32, 1247, 0.46, 300, 0.08), ("Jiang2014", 16, 402.5, 0.17, 300, 0.017),
                                ("Li2015", 143, 480, 0.28, 330, 1.14)):
    print(f"{lab}: ZT_calc={S_**2*g_*1e-4*1e-6*T_/k_:.4f} (T={T_}) ZT_rep={z_}")
# Chen 2010: implied sigma = ZT kappa / (S^2 T)
for S_, T_, z_ in ((-65, 300, 0.45), (-70, 300, 0.45), (-75, 350, 0.9)):
    print(f"Chen2010 S={S_} T={T_} ZT={z_}: sigma={z_*0.75/((S_*1e-6)**2*T_)/100:.1f} S/cm")
# Eq. (2): textbook form (+TC/TH) versus the form printed in the article (+TH/TC)
TH, TC = 350.0, 300.0
for z_ in (0.45, 0.9, 0.675):
    r_ = (1 + z_) ** 0.5
    a = (TH - TC) / TH * (r_ - 1) / (r_ + TC / TH)
    b = (TH - TC) / TH * (r_ - 1) / (r_ + TH / TC)
    print(f"Eq2 ZT={z_}: eta(+TC/TH)={a:.5f} eta(+TH/TC, as printed)={b:.5f}")
