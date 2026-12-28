#!/usr/bin/env python3
"""Harmonic free energies from the output of vib.py, and the "ice - ice-free" differences.

  thermo.py DIR [DIR...]

For each structure NAME.json/NAME.freq in DIR: E, zero-point energy, F(T) = E + F_vib(T) + F_rot(T) with quantum harmonic
oscillators for all 3N-6 vibrations and a classical rigid rotor for the whole cluster (symmetry number 1). The class of a
structure (ice core yes/no) follows water.py (largest CHILL+ group >= 10). For each class: the structure with the lowest F,
and the superposition over all listed minima F_class = -RT ln sum exp(-F_i/RT). Temperatures in K, energies in kJ/mol.
"""
import json, math, sys
from pathlib import Path
import numpy as np

R = 0.00831446262          # kJ/mol/K
CM = 0.01196265            # kJ/mol per 1/cm
KB, H, AMU_A2 = 1.380649e-23, 6.62607015e-34, 1.66053906660e-47
TS = [0, 25, 50, 75, 100, 125, 150, 175, 200]
INTRA = 1300.0             # 1/cm; the 3N modes above this are the intramolecular bends and stretches (none lie in 1100-1550)


def fvib(w, t):
    e = CM * w[w > 0]
    return e.sum() / 2 + (R * t * np.log(-np.expm1(-e / (R * t))).sum() if t else 0.0)


def frot(inertia, t):
    if not t:
        return 0.0
    q = math.sqrt(math.pi) * (8 * math.pi ** 2 * KB * t / H ** 2) ** 1.5 * math.sqrt(np.prod(np.array(inertia) * AMU_A2))
    return -R * t * math.log(q)


def load(dirs):
    out = []
    for d in dirs:
        for j in sorted(Path(d).glob("*.json")):
            r = json.loads(j.read_text())
            f = np.loadtxt(j.with_suffix(".freq"))
            r["wH"], r["wD"] = f[:, 0], f[:, 1]
            r["ice"] = r["core"] >= 10
            out.append(r)
    return out


def F(r, t, iso="H"):
    return r["E"] + fvib(r["w" + iso], t) + frot(r["inertia_" + ("H2O" if iso == "H" else "D2O")], t)


def crossing(ts, d):
    for a, b, x, y in zip(ts, ts[1:], d, d[1:]):
        if x == 0 or x * y < 0:
            return a + (b - a) * x / (x - y)
    return None


def main():
    rs = load(sys.argv[1:])
    # duplicates: same minimum reached twice
    rs.sort(key=lambda r: r["E"])
    keep = []
    for r in rs:
        if any(abs(r["E"] - k["E"]) < 0.01 and abs(fvib(r["wH"], 0) - fvib(k["wH"], 0)) < 0.05 for k in keep):
            print(f"duplicate minimum dropped: {r['file']} E = {r['E']:.4f}")
            continue
        keep.append(r)
    rs = keep
    print(f"{'structure':48s} {'ice':>3s} {'core':>4s} {'HB':>4s} {'E':>11s} {'force':>7s} {'imag':>4s} {'lowest':>6s} {'ZPE':>8s} {'ZPEint':>7s} "
          + " ".join(f"F{t:<6d}" for t in TS[1:]) + "  ZPE_D2O F150_D2O")
    for r in rs:
        w = r["wH"]
        print(f"{r['file']:48s} {'yes' if r['ice'] else 'no':>3s} {r['core']:4d} {r['bonds']:4d} {r['E']:11.4f} {r['force']:7.1e} {r['imag_H2O']:4d} {w[w > 0].min():6.1f} "
              f"{fvib(w, 0):8.2f} {fvib(w[w < INTRA], 0):7.2f} " + " ".join(f"{F(r, t):7.2f}" for t in TS[1:]) + f"  {fvib(r['wD'], 0):7.2f} {F(r, 150, 'D'):8.2f}")
    ice = [r for r in rs if r["ice"]]
    free = [r for r in rs if not r["ice"]]
    print(f"\n{len(free)} ice-free and {len(ice)} ice minima")
    lo = lambda g, t, iso="H": min(g, key=lambda r: F(r, t, iso))
    print("\nice - ice-free, lowest F in each class (kJ/mol):")
    print(f"{'T':>4s} {'dF H2O':>8s} {'ice':>40s} {'ice-free':>40s} {'dF D2O':>8s} {'dF superpos.':>12s}")
    grid = list(range(0, 301, 1))
    for t in TS + [250, 300]:
        a, b = lo(ice, t), lo(free, t)
        sup = "" if not t else f"{(-R * t * np.log(np.exp(-(np.array([F(r, t) for r in ice]) - F(a, t)) / (R * t)).sum()) + F(a, t)) - (-R * t * np.log(np.exp(-(np.array([F(r, t) for r in free]) - F(b, t)) / (R * t)).sum()) + F(b, t)):12.2f}"
        print(f"{t:4d} {F(a, t) - F(b, t):8.2f} {a['file']:>40s} {b['file']:>40s} {F(lo(ice, t, 'D'), t, 'D') - F(lo(free, t, 'D'), t, 'D'):8.2f} {sup}")
    d = [F(lo(ice, t), t) - F(lo(free, t), t) for t in grid]
    dd = [F(lo(ice, t, "D"), t, "D") - F(lo(free, t, "D"), t, "D") for t in grid]
    print(f"\nlowest-F ordering changes sign at T = {crossing(grid, d)} K (H2O), {crossing(grid, dd)} K (D2O); None = no change in 0-300 K")
    print("\npairwise: T at which F(ice) - F(ice-free) changes sign, for every ice / ice-free pair (None = no change in 0-300 K)")
    print(f"{'':40s} " + " ".join(f"{b['file'][-14:]:>15s}" for b in free))
    for a in ice:
        row = []
        for b in free:
            c = crossing(grid, [F(a, t) - F(b, t) for t in grid])
            row.append(f"{a['E'] - b['E']:+7.2f}/{('%4.0f' % c) if c is not None else '   -':>4s}K")
        print(f"{a['file'][-40:]:40s} " + " ".join(f"{x:>15s}" for x in row))
    print("\n(entries: dE / crossing temperature)")
    # decomposition of the lowest pair at 0 K and 150 K
    for t in (0, 150):
        a, b = lo(ice, t), lo(free, t)
        parts = lambda r: (r["E"], fvib(r["wH"][r["wH"] < INTRA], t), fvib(r["wH"][r["wH"] >= INTRA], t), frot(r["inertia_H2O"], t))
        pa, pb = parts(a), parts(b)
        print(f"\nT = {t} K, lowest pair {a['file']} - {b['file']}: dE {pa[0] - pb[0]:+.2f}, d(F_vib < {INTRA:.0f}/cm) {pa[1] - pb[1]:+.2f}, "
              f"d(F_vib >= {INTRA:.0f}/cm) {pa[2] - pb[2]:+.2f}, dF_rot {pa[3] - pb[3]:+.2f}, total {sum(pa) - sum(pb):+.2f}")
    # class averages of the vibrational part (no energy)
    for t in (0, 150):
        v = lambda g: [fvib(r["wH"], t) + frot(r["inertia_H2O"], t) for r in g]
        vi, vf = v(ice), v(free)
        print(f"T = {t} K: vibrational+rotational part, mean over ice {np.mean(vi):.2f} (range {min(vi):.2f} to {max(vi):.2f}), "
              f"ice-free {np.mean(vf):.2f} ({min(vf):.2f} to {max(vf):.2f}), difference of means {np.mean(vi) - np.mean(vf):+.2f}")
    # vibrational correction F - E for every ice / ice-free pair, and its dependence on E within each class
    print("\nvibrational correction d(F - E), ice minus ice-free, over all pairs (kJ/mol):")
    for t in (0, 50, 100, 150, 200):
        c = np.array([(F(a, t) - a["E"]) - (F(b, t) - b["E"]) for a in ice for b in free])
        print(f"  T = {t:3d} K: mean {c.mean():+6.2f}, sd {c.std(ddof=1):5.2f}, min {c.min():+6.2f}, max {c.max():+6.2f}, pairs favouring ice {int((c < 0).sum())}/{len(c)}")
    for t in (0, 150):
        for name, g in (("ice", ice), ("ice-free", free)):
            e = np.array([r["E"] for r in g])
            v = np.array([F(r, t) - r["E"] for r in g])
            b, a0 = np.polyfit(e, v, 1)
            print(f"  T = {t:3d} K, {name:8s}: slope d(F - E)/dE = {b:+.3f}, residual sd {np.std(v - (a0 + b * e), ddof=2):.2f} ({len(g)} minima)")


if __name__ == "__main__":
    main()
