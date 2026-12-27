#!/usr/bin/env python3
"""Ice-minus-no-ice gaps from harm2.py output. Ice/no-ice from the water.py check ice core (>= 10 molecules).
Usage: python gaps2.py harm2-out.txt cores.txt [reference harmonic-out.txt]"""
import sys
rows = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith("file")]
core = {l.split()[0]: int(l.split()[1]) for l in open(sys.argv[2]) if l.strip()}
ref = {}
if len(sys.argv) > 3:
    for l in open(sys.argv[3]):
        w = l.split()
        if w and w[0] != "file":
            ref[w[0]] = [float(x) for x in (w[4], w[10], w[11], w[12], w[13], w[14], w[15])]
cols = ["E", "zpe", "F50", "F100", "F150", "zpeD", "FD150"]
data = {}
for w in rows:
    v = [float(x) for x in (w[4], w[11], w[12], w[13], w[14], w[15], w[16])]
    data[w[0]] = (w[1], int(w[2]), v)
    if int(w[7]) or float(w[8]) <= 0:
        print("IMAGINARY MODE:", w[0])
print("lowest frequency over all structures (cm^-1):", min(float(w[8]) for w in rows),
      "; largest removed |nu| (cm^-1):", max(float(w[10]) for w in rows),
      "; largest residual gradient:", max(float(w[5]) for w in rows))
if ref:
    print("per-structure difference mine - reference (kJ/mol), max |diff| per column:")
    mx = [0.0] * 7
    for f, (m, n, v) in data.items():
        if f in ref:
            d = [a - b for a, b in zip(v, ref[f])]
            mx = [max(x, abs(y)) for x, y in zip(mx, d)]
    print("  " + "  ".join(f"{c}={x:.4f}" for c, x in zip(cols, mx)), f"(n structures = {sum(f in ref for f in data)})")
print("structures: file model n core E zpe F150")
for f, (m, n, v) in sorted(data.items(), key=lambda t: (t[1][0], t[1][1], t[0])):
    print(f"  {f} {m} {n} core={core[f]} E={v[0]:.4f} zpe={v[1]:.3f} F150={v[4]:.3f}")
for sel, key in (("lowest E on each side", lambda v: v[0]), ("lowest E+F(150K) on each side", lambda v: v[0] + v[4])):
    print(f"\ngap ice - no ice, {sel}: model n | dE dE+dZPE dF50 dF100 dF150 dF150(D2O) | reduction at 150 K | picks")
    for m in ("tip4p", "tip4p-2005", "tip4p-ice"):
        for n in (90, 123, 150, 175, 200, 293):
            side = {True: [], False: []}
            for f, (mm, nn, v) in data.items():
                if mm == m and nn == n:
                    side[core[f] >= 10].append((key(v), f, v))
            if not side[True] or not side[False]:
                continue
            _, fi, vi = min(side[True]); _, fn, vn = min(side[False])
            dE = vi[0] - vn[0]
            g = [dE, dE + vi[1] - vn[1]] + [dE + vi[k] - vn[k] for k in (2, 3, 4)] + [dE + vi[6] - vn[6]]
            red = (dE - g[4]) / dE * 100 if dE > 0 else float("nan")
            print(f"  {m} {n} | " + " ".join(f"{x:+.1f}" for x in g) + f" | {red:.0f}% | {fi} vs {fn}")
