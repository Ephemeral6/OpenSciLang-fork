"""Consistency check of Eq. (7) in Johansson et al., J. Appl. Phys. 131, 063902 (2022).

Eq. (7): Tc = (w_log/1.2) * exp[-1.04(1+lam) / (lam(1-0.62 mu) - mu)]
For fixed lam and w_log, Tc(mu1)/Tc(mu2) depends on lam only.
Text, Sec. III.C: QE lam = 0.649 at 0 GPa; QE Tc(mu*=0.16) = 9.45 K; Tc(mu*=0.01) = 38.7 K.
"""
import math
from scipy.optimize import brentq

def expo(lam, mu):
    return -1.04 * (1 + lam) / (lam * (1 - 0.62 * mu) - mu)

def tc(wlog, lam, mu):
    return wlog / 1.2 * math.exp(expo(lam, mu))

def ratio(lam, mu_lo=0.01, mu_hi=0.16):
    return math.exp(expo(lam, mu_lo) - expo(lam, mu_hi))

def lam_from_ratio(r, mu_lo=0.01, mu_hi=0.16):
    return brentq(lambda l: ratio(l, mu_lo, mu_hi) - r, 0.25, 5.0)

def ad_full(wlog, lam, mu, w2_over_wlog):
    """Allen-Dynes 1975 with strong-coupling and shape factors f1, f2."""
    L1 = 2.46 * (1 + 3.8 * mu)
    L2 = 1.82 * (1 + 6.3 * mu) * w2_over_wlog
    f1 = (1 + (lam / L1) ** 1.5) ** (1 / 3)
    f2 = 1 + (w2_over_wlog - 1) * lam ** 2 / (lam ** 2 + L2 ** 2)
    return f1 * f2 * tc(wlog, lam, mu)

lam0, T16, T01 = 0.649, 9.45, 38.7
print("== 1. ratio test at lam = 0.649 ==")
print(f"predicted Tc(0.01)/Tc(0.16) = {ratio(lam0):.4f}; paper 38.7/9.45 = {T01/T16:.4f}")
w = T16 / (math.exp(expo(lam0, 0.16)) / 1.2)
print(f"w_log implied by 9.45 K: {w:.1f} K = {w*0.0861733:.2f} meV")
print(f"Tc(mu*=0.01) at that w_log: {tc(w, lam0, 0.01):.2f} K; Tc(mu*=0) = {tc(w, lam0, 0.0):.2f} K")
w01 = T01 / (math.exp(expo(lam0, 0.01)) / 1.2)
print(f"w_log implied by 38.7 K at lam=0.649: {w01:.1f} K = {w01*0.0861733:.2f} meV")

print("== 2. rounding envelope ==")
lo = min(tc(T * 1.2 / math.exp(expo(l, 0.16)), l, 0.01) for l in (0.6485, 0.6495) for T in (9.445, 9.455))
hi = max(tc(T * 1.2 / math.exp(expo(l, 0.16)), l, 0.01) for l in (0.6485, 0.6495) for T in (9.445, 9.455))
print(f"Tc(0.01) over lam in [0.6485,0.6495], Tc16 in [9.445,9.455]: {lo:.2f} .. {hi:.2f} K")
print(f"ratio from 38.65/9.455 .. 38.75/9.445: {38.65/9.455:.4f} .. {38.75/9.445:.4f}")

print("== 3. what would make both numbers consistent ==")
lr = lam_from_ratio(T01 / T16)
print(f"lam needed (mu* = 0.16, 0.01 fixed): {lr:.4f}; w_log = {T16*1.2/math.exp(expo(lr,0.16)):.1f} K")
mu_hi = brentq(lambda m: ratio(lam0, 0.01, m) - T01 / T16, 0.10, 0.25)
print(f"mu* in the '0.16' run needed at lam=0.649: {mu_hi:.4f}")
mu_lo = brentq(lambda m: ratio(lam0, m, 0.16) - T01 / T16, -0.2, 0.15)
print(f"mu* in the '0.01' run needed at lam=0.649: {mu_lo:.4f}")
print(f"lam = 0.643 (Fig. 8 caption): Tc(0.01) = {T16*ratio(0.643):.2f} K")
print(f"lam = 0.621 (EPW) with EPW 8.54 K: Tc(0.01) = {8.54*ratio(0.621):.2f} K")

print("== 4. full Allen-Dynes (f1 f2), same w_log/lam for both mu* ==")
for r2 in (1.0, 1.1, 1.2, 1.3, 1.5):
    rr = ad_full(1, lam0, 0.01, r2) / ad_full(1, lam0, 0.16, r2)
    print(f"  w2/wlog = {r2}: ratio {rr:.4f}, Tc(0.01) = {T16*rr:.2f} K")

print("== 5. original McMillan 1968 form (Theta/1.45, denominator lam - mu(1+0.62 lam)) ==")
print("  prefactor cancels in the ratio; denominator identical -> same ratio", f"{ratio(lam0):.4f}")

print("== 6. controls ==")
# positive control: synthetic pair generated from Eq. (7) must give back its lam
for l in (0.476, 0.649, 1.498):
    print(f"  synthetic lam={l}: recovered {lam_from_ratio(ratio(l)):.4f}")
# negative control: sign error in denominator, lam - mu(1 - 0.62 lam)
alt = math.exp(-1.04*(1+lam0)/(lam0-0.01*(1-0.62*lam0)) + 1.04*(1+lam0)/(lam0-0.16*(1-0.62*lam0)))
print(f"  denominator sign-error variant ratio: {alt:.4f} (differs, detectable)")
# Conclusion text: 'underestimate Tc by over 20 K' with mu*=0.16
print(f"  39 K - 9.45 K = {39-9.45:.2f} K (text: 'over 20 K')")
