"""Level crossings of the 4x8 cylinder from the precise Lanczos runs.
pr/s0_*: S^z=0 sector (sT,sRy,sRx,sF)=(+,+,+,+) holding the ground state, singlets and quintets;
pr/s2_*: S^z=2 sector (+,+,+), lowest = E_2; pr/s1_*: S^z=0 sector (-,+,-,-), lowest = E_1.
E_0* = lowest level of s0 above the ground state that is not an S^z=2 level (|dE|<1e-7).
Ritz values with residual estimate < 1e-7 are used. maxres = largest residual estimate among E_2 (or E_1) and
all s0 levels up to E_0*, with cw.py's copy-wise minimum (a selection filter only: for clusters of Ritz copies it
depends on rounding; conv.py gives the rotation-invariant cluster residual); m = actual Lanczos steps of the s0 and
s2 (or s1) runs.  Usage: python crossings.py pr"""
import glob
import os
import re
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cw import good_ritz

d = sys.argv[1]


def load(prefix):
    out, steps = {}, {}
    for fn in glob.glob(os.path.join(d, prefix + "_g*.ab")):
        g = float(re.search(r"_g([\d.]+)\.ab$", fn).group(1))
        with open(fn) as f:
            f.readline()
            ab = np.loadtxt(f, ndmin=2)
        steps[g] = len(ab)
        out[g] = [(e, r) for e, r in good_ritz(ab[:, 0], ab[:, 1], nkeep=8) if r < 1e-7]
    out["m"] = steps
    return out


s0, s1, s2 = load("s0"), load("s1"), load("s2")


def e0star(g):
    lv = [e for e, r in s0[g]][1:]
    q = [e for e, r in s2.get(g, [])]
    sing = [e for e in lv if all(abs(e - x) > 1e-7 for x in q)]
    return sing[0], lv


def root(gs, F):
    """cubic through the 4 points nearest the sign change; returns root and bracket of the data"""
    gs, F = np.array(gs), np.array(F)
    k = int(np.nonzero(np.sign(F[:-1]) != np.sign(F[1:]))[0][0])
    sel = slice(max(0, k - 1), min(len(gs), k + 3))
    c = np.polyfit(gs[sel] - gs[k], F[sel], len(gs[sel]) - 1)
    r = np.roots(c).real + gs[k]
    r = [x for x in r if gs[k] <= x <= gs[k + 1]]
    return r[0], (gs[k], gs[k + 1])


print("Q: F_2 = E_2 - E_0*")
gq = sorted(g for g in s2 if g in s0 and g != "m")
FQ = []
for g in gq:
    es, lv = e0star(g)
    e2 = s2[g][0][0]
    FQ.append(e2 - es)
    rmax = max([r for e, r in s0[g] if e <= es + 1e-12] + [s2[g][0][1]])
    print(f"  g={g:.6f} E0={s0[g][0][0]:.10f} E2={e2:.10f} E0*={es:.10f} F2={e2 - es:+.10f} maxres {rmax:.0e} m {s0['m'][g]}/{s2['m'][g]}  s0 levels {' '.join(f'{x:.8f}' for x in lv[:4])}")
print("T: F_1 = E_1 - E_0*")
gt = sorted(g for g in s1 if g in s0 and g != "m")
FT = []
for g in gt:
    es, lv = e0star(g)
    e1 = s1[g][0][0]
    FT.append(e1 - es)
    rmax = max([r for e, r in s0[g] if e <= es + 1e-12] + [s1[g][0][1]])
    print(f"  g={g:.6f} E0={s0[g][0][0]:.10f} E1={e1:.10f} E0*={es:.10f} F1={e1 - es:+.10f} maxres {rmax:.0e} m {s0['m'][g]}/{s1['m'][g]}")
for name, gs, F in [("Q_4", gq, FQ), ("T_4", gt, FT)]:
    if len(gs) >= 2 and np.any(np.sign(F) != np.sign(F[0])):
        r, br = root(gs, F)
        print(f"{name}: sign change in ({br[0]}, {br[1]}); local cubic interpolation root {r:.9f}")
