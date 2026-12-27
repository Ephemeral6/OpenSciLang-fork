"""αUI recomputation for Gutiérrez-Guerra et al. (2024), Ocean Sci. 20, 1291-1308.
Standard library only. Slopes are transcribed by hand from the PDF (°C per decade).
Run: python -I alpha_ui.py
"""
import math, itertools

def alpha(s_up, s_oc, k=1.0):
    # vectors (1, k*s) in time-temperature space; signed angle Up -> Oc
    cross = k * s_oc - k * s_up          # (1,ks_up) x (1,ks_oc) z-component
    dot = 1 + k * k * s_up * s_oc
    return math.degrees(math.atan2(cross, dot))

def interval(s_up, s_oc, k=1.0, h=0.005):
    vals = [alpha(s_up + a, s_oc + b, k) for a in (-h, h) for b in (-h, h)]
    # alpha is monotone in each slope on these ranges, corners suffice
    return min(vals), max(vals)

# Sect. 4.3 text (p. 1298-1299): UP used in Sect. 4.4 and OC1
text = {"CalUS": (-0.06, 0.14), "CanUS": (-0.15, 0.20), "HuUS": (-0.30, -0.06), "BeUS": (-0.23, 0.14)}
# Fig. 4 right-hand labels as printed (pp. 1299-1300): (UP used, OC1 label, DW1 label)
fig4 = {"CalUS": (-0.08, 0.22, 0.14), "CanUS": (-0.15, 0.29, 0.20), "HuUS": (-0.30, -0.04, -0.06), "BeUS": (-0.20, 0.57, 0.14)}
printed_44 = {"CalUS": 11, "CanUS": 20, "HuUS": 14, "BeUS": 21}   # Sect. 4.4 p. 1301
printed_f5 = {"CalUS": 12, "CanUS": 20, "HuUS": 14, "BeUS": 20}   # Fig. 5 p. 1301

def verdict(lo, hi, deg):
    return "compatible" if (lo <= deg + 0.5 and hi >= deg - 0.5) else "INCOMPATIBLE"

print("== Part 1: kappa = 1 (degC/decade) reproduces printed angles? ==")
for b, (u, o) in text.items():
    lo, hi = interval(u, o)
    print(f"{b:6s} text slopes UP={u:+.2f} OC1={o:+.2f}: alpha={alpha(u,o):6.2f}  half-ULP [{lo:6.2f},{hi:6.2f}]  vs Sect.4.4 {printed_44[b]}: {verdict(lo,hi,printed_44[b])}")
print()
print("== Part 2: Fig. 4 labels, literal vs OC1<->DW1 swapped ==")
for b, (u, oc_lab, dw_lab) in fig4.items():
    for name, o in (("literal OC1", oc_lab), ("swapped (DW1 label)", dw_lab)):
        lo, hi = interval(u, o)
        print(f"{b:6s} {name:20s} UP={u:+.2f} OC={o:+.2f}: alpha={alpha(u,o):6.2f} [{lo:6.2f},{hi:6.2f}]  Fig5 {printed_f5[b]}: {verdict(lo,hi,printed_f5[b])}; Sect4.4 {printed_44[b]}: {verdict(lo,hi,printed_44[b])}")
print()
print("Sect. 5 (p. 1305) CalUS 10 deg vs text slopes:", verdict(*interval(*text['CalUS']), 10), "; vs Fig.4 slopes:", verdict(*interval(-0.08, 0.14), 10))
print("HuUS with OC1=+0.06 as printed on p.1298:", round(alpha(-0.30, 0.06), 2), verdict(*interval(-0.30, 0.06), 14))
print()
print("== Part 3: unit dependence (s -> kappa*s) using Sect. 4.3 text slopes ==")
units = [("degC/yr", 0.1), ("degC/decade", 1.0), ("degF/decade", 1.8), ("degC/40yr", 4.0), ("degC/century", 10.0), ("mK/yr", 100.0)]
for name, k in units:
    row = {b: alpha(u, o, k) for b, (u, o) in text.items()}
    rank = " > ".join(sorted(row, key=row.get, reverse=True))
    print(f"{name:13s} k={k:6.1f}: " + "  ".join(f"{b}={v:7.2f}" for b, v in row.items()) + f"   rank: {rank}")
print("CalUS with Fig.4 UP (-0.08) and OC 0.14, degF/decade:", round(alpha(-0.08, 0.14, 1.8), 2), " HuUS:", round(alpha(-0.30, -0.06, 1.8), 2))
su, so = text["HuUS"]
kstar = 1 / math.sqrt(su * so)
print(f"HuUS same-sign maximum: kappa* = {kstar:.3f}, alpha = {alpha(su, so, kstar):.2f}")
# single-argument arctan vs atan2 at kappa = 10 for CanUS
u, o = text["CanUS"]; k = 10
print("CanUS k=10 dot =", round(1 + k*k*u*o, 3), " arctan(y/x) =", round(math.degrees(math.atan((k*o-k*u)/(1+k*k*u*o))), 2), " atan2 =", round(alpha(u, o, k), 2))
# uniform warming shift c leaves s_oc - s_up unchanged but changes alpha
print("CanUS with +0.50 shift:", round(alpha(u+0.5, o+0.5), 2), " (unshifted", round(alpha(u, o), 2), ")")
print()
print("== Controls ==")
# positive control: unit-free definition (angle between normalized trends) is invariant
def alpha_dimless(s_up, s_oc, k, ref):
    # nondimensionalise slope by a reference slope expressed in the same unit
    return alpha(s_up * k / (ref * k), s_oc * k / (ref * k))
print("positive control, dimensionless form invariant under kappa:", all(abs(alpha_dimless(-0.06, 0.14, k, 0.1) - alpha_dimless(-0.06, 0.14, 1, 0.1)) < 1e-12 for _, k in units))
# identity check alpha == atan(s_oc)-atan(s_up) inside principal range
ok = all(abs(alpha(u, o, k) - math.degrees(math.atan(k*o) - math.atan(k*u))) < 1e-9 for (u, o) in text.values() for _, k in units)
print("identity alpha = atan(k s_oc) - atan(k s_up):", ok)
# negative control: injected error (CalUS UP -0.06 -> -0.16) must be flagged incompatible with 11
print("negative control, CalUS UP=-0.16 vs 11 deg:", verdict(*interval(-0.16, 0.14), 11))
