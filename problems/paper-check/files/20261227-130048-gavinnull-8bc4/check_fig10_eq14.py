# Digitize Fig. 10 of Appelbaum et al., Energies 2024, 17, 5089 (embedded bitmap, 666x552 px)
# and evaluate Eq. (14). Usage: python -I check_fig10_eq14.py paper.pdf
import sys, math
import numpy as np
import pymupdf as fitz

print("python", sys.version.split()[0], "pymupdf", fitz.VersionBind, "numpy", np.__version__)
Hc, beta = 2.12, 20.0
for phi, d0 in ((32 + 6/60, -23.45), (32 + 6/60, -23.44), (32.0, -23.45)):
    alpha = math.degrees(math.asin(math.cos(math.radians(phi - d0))))
    D = Hc * math.sin(math.radians(beta)) / math.tan(math.radians(alpha))
    print("Eq14 phi=%.4f d0=%.2f alpha=%.4f D=%.4f m" % (phi, d0, alpha, D))
    # Eq. (5) at solar noon (gammaS = gammaC = 0) with the printed D = 1.05 m
    cb, sb = Hc * math.cos(math.radians(beta)), Hc * math.sin(math.radians(beta))
    hsh = Hc * (1 - (1.05 + cb) / (cb + sb / math.tan(math.radians(alpha))))
    print("  Eq5 noon (gammaS=0) shadow height on row 2 with D=1.05 m: %.2f mm" % (1000*hsh))

doc = fitz.open(sys.argv[1])
xref = doc[10].get_images(full=True)[0][0]          # page 11, Figure 10
pix = fitz.Pixmap(doc, xref)
a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].astype(int)
g = a.sum(axis=2) / 3
rows = g[:, 120:440].mean(axis=1); cols = g[100:480, :].mean(axis=0)
y7 = 20 + int(np.argmin(rows[30:40])) + 10           # top frame line (7 %)
y0 = 480 + int(np.argmin(rows[480:500]))             # x-axis line (0 %)
x10 = 60 + int(np.argmin(cols[60:80]))               # left axis (Lc = 10 m)
x40 = 600 + int(np.argmin(cols[600:620]))            # right frame (Lc = 40 m)
print("calibration px: y(7%%)=%d y(0%%)=%d x(10m)=%d x(40m)=%d size=%dx%d" % (y7, y0, x10, x40, pix.width, pix.height))
R, G, B = a[:, :, 0], a[:, :, 1], a[:, :, 2]
masks = {"Hw=1": (B > 200) & (R < 80) & (G < 80),
         "Hw=2": (R > 200) & (G < 80) & (B < 80),
         "Hw=3": (G > 180) & (R < 120) & (B < 120),
         "Hw=4": (R > 100) & (R < 170) & (G < 90) & (B > 110)}
table1 = {"Hw=2": [1.8, 1.0, 0.7, 0.5], "Hw=3": [4.1, 2.3, 1.6, 1.2], "Hw=4": [6.8, 3.7, 2.6, 2.0]}
table2 = [0.39, 0.47, 0.50, 0.51]
print("Lc  curve  fig10[%]  table1_wall[%]  table2_interrow[%]  fig10-table1")
for k, Lc in enumerate((10, 20, 30, 40)):
    x = round(x10 + (Lc - 10) / 30 * (x40 - x10))
    xs = range(x, x + 3) if Lc == 10 else (range(x - 3, x + 1) if Lc == 40 else range(x - 1, x + 2))
    for name, m in masks.items():
        ys = [y for xx in xs for y in np.nonzero(m[y7:y0, xx])[0] + y7]
        if not ys:
            print(Lc, name, "not found"); continue
        v = (y0 - np.mean(ys)) / (y0 - y7) * 7
        t = table1.get(name, [None] * 4)[k]
        print("%2d  %s  %.2f  %s  %.2f  %s" % (Lc, name, v, t, table2[k], "%+.2f" % (v - t) if t else "-"))
