#!/usr/bin/env python3
"""Follow-up checks after review: error of the A_anh difference, dependence of F - E on E within each class,
hydrogen-bond changes within each skeleton, exact temperatures where the lowest ice-free structure changes,
and the four earlier MB-pol structures that were not in the 12-structure set (vib-extra/).

  python checks.py .        (in this directory; needs only numpy; seconds)
"""
import os, sys
import numpy as np
import thermo, families

D = sys.argv[1]

print("1. A_anh difference (ice - ice-free) from U_anh(T) = aT^2 + bT^3 fitted at 100 and 150 K")
print("   A(100) = -2 U(100) + (4/9) U(150),  A(150) = -3.375 U(100) + 0.5 U(150)")
u = {("ice", 100): [20.53, 29.83, 29.81], ("ice", 150): [63.06, 66.17, 71.51],      # md-summary.txt, seeds 1, 2, 3
     ("free", 100): [29.53, 30.18, 26.34], ("free", 150): [69.37, 82.51, 61.90]}
u = {k: np.array(v) for k, v in u.items()}
se = lambda x: x.std(ddof=1) / np.sqrt(len(x))
d = {t: u["ice", t] - u["free", t] for t in (100, 150)}
s = {t: np.hypot(se(u["ice", t]), se(u["free", t])) for t in (100, 150)}
for t, (c1, c2) in ((100, (-2.0, 4 / 9)), (150, (-3.375, 0.5))):
    a = c1 * d[100].mean() + c2 * d[150].mean()
    ind = np.hypot(c1 * s[100], c2 * s[150])
    paired = se(c1 * d[100] + c2 * d[150])
    print(f"   T = {t} K: dA_anh = {a:+.2f}, SE {ind:.2f} (seeds independent), {paired:.2f} (seeds paired)")

rs = thermo.load([os.path.join(D, "vib")])
print("\n2. F - E against E within each class (H2O)")
for t in (0, 150):
    for cls, name in ((True, "ice"), (False, "ice-free")):
        g = [r for r in rs if r["ice"] == cls]
        e = np.array([r["E"] for r in g])
        v = np.array([thermo.F(r, t) - r["E"] for r in g])
        b, a0 = np.polyfit(e, v, 1)
        r = np.corrcoef(e, v)[0, 1]
        print(f"   T = {t:3d} K {name:8s} ({len(g):2d}): slope {b:+.3f}, r {r:+.3f}, fitted change over the E range {b * (e.max() - e.min()):+.2f}, residual sd {np.std(v - a0 - b * e, ddof=2):.2f}")

print("\n3. Hydrogen bonds compared with the first structure of each skeleton (families.txt; water.bonds criterion)")
xyz = lambda n: families.read(os.path.join(D, f"mb-pol-tight-{n}.xyz"))[1]
und = lambda h: {tuple(sorted(p)) for p in h}
skel = {1: ["new150-tip4p", "tip4p-n150-i"], 2: ["tip4p-n150-noice-seed1", "tip4p-n150-noice-seed3", "tip4p-n150-noice-seed2"],
        3: ["tip4p-n150-flip-u", "tip4p-ice-n150-u", "tip4p-n150-u"], 4: ["tip4p-n150-ice-seed1", "tip4p-n150-ice-seed3"],
        5: ["mbbh-n150-free-s31", "mbbh-n150-free-s34", "mbbh-n150-free-s33", "from-bh-f150-t1"],
        6: ["mbbh-n150-ice-s44", "mbbh-n150-ice-s41", "from-c2b0-tip4p-n150-ice", "n150-ice"]}
for k, g in skel.items():
    ref = families.bonds(xyz(g[0]))
    for n in g[1:]:
        h = families.bonds(xyz(n))
        shared = und(ref) & und(h)
        rev = sum(1 for p in shared if (p in ref) != (p in h))
        print(f"   skeleton {k}: {n:24s} vs {g[0]:24s}: bonds {len(h)}/{len(ref)}, O-O pairs lost {len(und(ref) - und(h))}, gained {len(und(h) - und(ref))}, "
              f"shared {len(shared)} of which donor reversed {rev}")

print("\n4. Lowest-F ice-free structure on a 1 K grid (0-300 K)")
free = [r for r in rs if not r["ice"]]
for iso in ("H", "D"):
    prev = None
    for t in range(0, 301):
        b = min(free, key=lambda r: thermo.F(r, t, iso))["file"]
        if b != prev:
            print(f"   {iso}2O from {t} K: {b}")
            prev = b

ext = os.path.join(D, "vib-extra")
if os.path.isdir(ext):
    print("\n5. The four earlier MB-pol structures not in the 12-structure set, against the lowest-F ice-free structure of that set")
    new = {"new150-tip4p", "tip4p-n150-i", "tip4p-n150-ice-seed1", "tip4p-n150-ice-seed3", "tip4p-n150-noice-seed1", "tip4p-n150-noice-seed2",
           "tip4p-n150-noice-seed3", "tip4p-n150-flip-u", "tip4p-ice-n150-u", "tip4p-n150-u"}
    early = [r for r in rs if r["file"].replace("mb-pol-", "", 1) not in new]
    ef = [r for r in early if not r["ice"]]
    ei = [r for r in early if r["ice"]]
    print(f"   12-structure set: {len(ei)} ice, {len(ef)} ice-free")
    for r in thermo.load([ext]):
        w = r["wH"]
        gaps = []
        for t in range(0, 301):
            gaps.append(thermo.F(r, t) - min(thermo.F(q, t) for q in (ef + ei if r["ice"] else ef)))
        print(f"   {r['file']:52s} ice {'yes' if r['ice'] else 'no'} core {r['core']:2d} E {r['E']:11.4f} imag {r['imag_H2O']} lowest {w[w > 0].min():5.1f} "
              f"ZPE {thermo.fvib(w, 0):9.2f} F_vib(150) {thermo.fvib(w, 150):9.2f}; F above the lowest of its class in the set: min {min(gaps):.2f} over 0-300 K")
