"""Exact-fraction checks of Wei et al. (arXiv:2609.33193v1) Table 3 and of the
concavity test applied to Morita et al.'s 6x6 'J2=0.6' ED value."""
from fractions import Fraction as F

# Wei Table 3 (page 14): g, E0 exact, E0/N, E_DMRG, printed (E_DMRG-E0)/|E0| in 1e-4
wei = [("0.40", "-19.0708202", "-0.5297450", "-19.0604506", "5.4"),
       ("0.45", "-18.5636661", "-0.5156574", "-18.5496834", "7.5"),
       ("0.50", "-18.1371475", "-0.5038097", "-18.1179292", "10.6"),
       ("0.55", "-17.8263972", "-0.4951777", "-17.8000652", "14.8"),
       ("0.60", "-17.7565894", "-0.4932386", "-17.7403613", "9.2"),
       ("0.65", "-18.2371629", "-0.5065879", "-18.2368670", "0.16"),
       ("0.70", "-19.0800441", "-0.5300012", "-19.0787294", "0.69")]
h = F(1, 2 * 10**7)  # half unit of the 7th decimal
for g, e0, en, ed, pr in wei:
    e0, en, ed = F(e0), F(en), F(ed)
    c = (ed - e0) / abs(e0) * 10**4
    lo = (ed - h - (e0 + h)) / abs(e0 - h) * 10**4  # smallest: gap shrinks, |E0| grows
    hi = (ed + h - (e0 - h)) / abs(e0 + h) * 10**4
    lo, hi = min(lo, hi), max(lo, hi)
    dec = len(pr.split('.')[1])
    q = F(1, 10**dec)
    # does the printed value's rounding interval intersect [lo, hi]?
    inter = not (F(pr) + q / 2 < lo or F(pr) - q / 2 > hi)
    pn = e0 / 36
    print(f"g={g} rel={float(c):.6f} interval=[{float(lo):.6f},{float(hi):.6f}] printed={pr} "
          f"consistent={inter}  E0/36={float(pn):.9f} printed E0/N={float(en)} diff={float(pn-en):+.2e}")

# Concavity: e(0.60) >= (e(0.55)+e(0.65))/2 since e(g) = inf of affine functions.
S = {"0.55": F("-0.495178"), "0.60": F("-0.493239"), "0.65": F("-0.506588")}  # S Table II, 36(A1) column
S65_B1 = F("-0.506582")
mor = F("-0.50381")
for name, e55, e65 in [("S (lower of A1/B1 at 0.65 = A1)", S["0.55"], min(S["0.65"], S65_B1)),
                       ("Wei total/36", F("-17.8263972") / 36, F("-18.2371629") / 36)]:
    rhs = (e55 + e65) / 2
    print(f"{name}: (e55+e65)/2 = {float(rhs):.10f}; Mor -0.50381 below by {float(rhs - mor):.7f}")
mvmc = F("-0.50355")
rhs = (S["0.55"] + S["0.65"]) / 2
print(f"Mor mVMC -0.50355 below S midpoint by {float(rhs - mvmc):.7f}")
t = F(1, 10**5)
print(f"with each of e55, e65, target shifted by 1e-5 in the unfavourable direction: "
      f"min gap ED {float(rhs - t - (mor + t)):.7f}, mVMC {float(rhs - t - (mvmc + t)):.7f}")
# Golubev et al. endpoints as transcribed in qsl-torus-sources (original NOT checked here)
rg = (F("-0.495177") + F("-0.506590")) / 2
print(f"Gol endpoints (transcribed, unchecked): midpoint {float(rg):.7f}; "
      f"mVMC gap minus 2e-5 = {float(rg - mvmc - 2 * t):.7f}")
# Wei 6x6 totals / 36 vs W16 Table I 8-decimal 6x6 ED column
for g, wt, w16 in [("0.45", "-18.5636661", "-0.51565739"), ("0.50", "-18.1371475", "-0.50380965"),
                   ("0.55", "-17.8263972", "-0.49517770"), ("0.60", "-17.7565894", "-0.49323859")]:
    d = F(wt) / 36 - F(w16)
    print(f"g={g} Wei/36 - W16 = {float(d):+.2e} (sum of half-units = {float(h / 36 + F(5, 10**9)):.2e})")
