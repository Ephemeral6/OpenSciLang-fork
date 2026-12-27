"""Peak positions of the vector curves of Fig. 3 (page 4, Si NCs) of arXiv:2311.01218v1.
x axis: tick at 398.2 pt = -80 meV, 535.2 pt = +20 meV.  Usage: python fig3_vec.py paper.pdf"""
import sys
import numpy as np
import fitz

def curve(dr):
    pts = []
    for it in dr["items"]:
        if it[0] == "l":
            pts += [it[1], it[2]]
        elif it[0] == "c":
            pts += [it[1], it[4]]
    a = np.array([(p.x, p.y) for p in pts])
    a = a[np.argsort(a[:, 0], kind="stable")]
    _, idx = np.unique(np.round(a[:, 0], 4), return_index=True)
    return a[idx, 0], a[idx, 1]

def E(x): return -80.0 + (x - 398.2) * 100.0 / (535.2 - 398.2)

d = fitz.open(sys.argv[1]); p = d[3]; drs = p.get_drawings()
panels = {"(a) Si87H76 R=8.6": (1, 2), "(b) Si147H100 R=9.6": (48, 49),
          "(c) Si281H172 R=11.9": (98, 99), "(d) Si465H228 R=14.9": (145, 146)}
for name, (kb, kr) in panels.items():
    for lab, k in (("sum", kb), ("n=1", kr)):
        x, y = curve(drs[k]); e = E(x)
        base = y.max(); h = base - y  # PDF y downward; baseline = lowest drawn point
        # local maxima on the Stokes side, -70..-2 meV, sorted by height
        pk = [i for i in range(1, len(h) - 1) if h[i] >= h[i-1] and h[i] > h[i+1] and -70 < e[i] < -2]
        pk.sort(key=lambda i: -h[i])
        top = h[pk[0]] if pk else 1
        s = ", ".join(f"{e[i]:6.2f}({h[i]/top:4.2f})" for i in pk[:6])
        print(f"{name:22s} {lab:4s} dx={np.median(np.diff(x))*100/137:5.3f} meV  peaks meV(rel.h): {s}")
