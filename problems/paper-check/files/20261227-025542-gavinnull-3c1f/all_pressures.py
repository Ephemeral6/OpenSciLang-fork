"""Ratio test of Eq. (7) at all pressures, using values digitized from the paper's figures.

lam: plateau of the dashed lambda(omega) curves at the right edge of Fig. 5(b)
     (left-axis ticks at rows 865.5 (0) ... 532 (2.0): lam = (865.5 - y)/166.75).
T16, T01: centres of the blue filled / open squares in Fig. 6 (fig6_blue.py);
     -5 GPa open square: top edge row 263 + 5 px (lower half hidden by a star);
     0 GPa open square hidden: value from extrapolating the -5 -> 0 GPa line segment
     (fig6_line.py, 37.83 K) plus the +0.2 K line-vs-square offset seen in the controls.
     5 and 10 GPa open squares are hidden by experimental symbols (not read).
Reading uncertainty taken as +-0.25 K (controls: line/square and calibration checks).
"""
import math
from scipy.optimize import brentq

def expo(lam, mu):
    return -1.04 * (1 + lam) / (lam * (1 - 0.62 * mu) - mu)
def ratio(lam):
    return math.exp(expo(lam, 0.01) - expo(lam, 0.16))
def lam_from_ratio(r):
    return brentq(lambda l: ratio(l) - r, 0.3, 5.0)

rows = [  # P, lam(Fig5b), T16(Fig6), T01(Fig6)
    (-20, (865.5 - 616.0) / 166.75, 41.25, 62.81),
    (-15, (865.5 - 694.0) / 166.75, 28.52, 54.77),
    (-10, (865.5 - 726.4) / 166.75, 20.08, 49.06),
    (-5,  (865.5 - 745.0) / 166.75, 13.52, (539 - 268.0) / 6.4),
    (0,   (865.5 - 757.5) / 166.75, 9.45, 37.83 + 0.2),
    (5,   (865.5 - 766.8) / 166.75, 6.56, None),
    (10,  (865.5 - 773.8) / 166.75, 4.61, None),
    (15,  (865.5 - 779.0) / 166.75, 3.28, 28.12),
    (20,  (865.5 - 783.3) / 166.75, 2.42, 26.02),
    (25,  (865.5 - 786.3) / 166.75, 2.03, 24.06),
]
e = 0.25
# Same test at every pressure: does the T01 reading interval [T01-u, T01+u] overlap the
# predicted interval? u = e, except u = 0.4 K for the extrapolated 0 GPa point.
# gap > 0: intervals separated by that many K; gap <= 0: they overlap.
print(" P    lam   T16    T01read(+-u)   T01pred(range)        gap   lam_implied(range)")
for P, lam, t16, t01 in rows:
    pred = t16 * ratio(lam)
    plo, phi = (t16 - e) * ratio(lam + 0.004), (t16 + e) * ratio(lam - 0.004)
    s = f"{P:+3d}  {lam:.3f}  {t16:5.2f}  "
    if t01 is None:
        print(s + f"  (hidden)       {pred:6.2f} ({plo:.2f}-{phi:.2f})")
        continue
    u = 0.4 if P == 0 else e
    gap = max(plo - (t01 + u), (t01 - u) - phi)
    li = lam_from_ratio(t01 / t16)
    llo = lam_from_ratio((t01 + u) / (t16 - e)); lhi = lam_from_ratio((t01 - u) / (t16 + e))
    print(s + f"{t01:6.2f}(+-{u:.2f})  {pred:6.2f} ({plo:.2f}-{phi:.2f})  {gap:+5.2f}  "
          f"{li:.3f} ({llo:.3f}-{lhi:.3f})")
print("text values at 0 GPa: lam=0.649, T16=9.45, T01=38.7 -> pred", round(9.45 * ratio(0.649), 2))

def gap(lam, t16, t01, u):
    plo, phi = (t16 - u) * ratio(lam + 0.004), (t16 + u) * ratio(lam - 0.004)
    return max(plo - (t01 + u), (t01 - u) - phi)
print("sensitivity: +15 GPa gap vs reading tolerance u (6.4 px per K)")
for px in (1.6, 1.8, 2.0):
    print(f"  u = {px} px = {px / 6.4:.4f} K: gap {gap(rows[7][1], 3.28, 28.12, px / 6.4):+.3f} K")
print("sensitivity: +25 GPa filled square only rows 523-529 visible (11-row marker)")
for yc, note in ((524, "top hidden"), (526, "visible midpoint"), (528, "bottom hidden")):
    t16 = (539 - yc) / 6.4
    print(f"  centre row {yc} ({note}): T16 {t16:.2f} K, pred {t16 * ratio(rows[9][1]):.2f} K, "
          f"gap {gap(rows[9][1], t16, 24.06, e):+.2f} K")
