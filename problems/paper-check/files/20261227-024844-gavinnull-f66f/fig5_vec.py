"""Extract the vector curves of Fig. 5 (page 6) of arXiv:2311.01218v1 and measure
ZPL widths, Stokes / anti-Stokes peak heights.  Usage: python fig5_vec.py paper.pdf"""
import sys, math
import numpy as np
import fitz

KB = 8.617333262e-2  # meV/K

def curve(dr):
    pts = []
    for it in dr["items"]:
        if it[0] == "l":
            pts += [it[1], it[2]]
        elif it[0] == "c":
            pts += [it[1], it[4]]
    a = np.array([(p.x, p.y) for p in pts])
    a = a[np.argsort(a[:, 0], kind="stable")]
    # merge duplicate x
    xs, idx = np.unique(np.round(a[:, 0], 4), return_index=True)
    return a[idx, 0], a[idx, 1]

def fwhm(x, h):
    """x ascending, h = height above baseline. Width at half max around the global max (linear interp)."""
    i = int(np.argmax(h)); half = h[i] / 2
    j = i
    while j > 0 and h[j] > half: j -= 1
    xl = x[j] + (half - h[j]) * (x[j + 1] - x[j]) / (h[j + 1] - h[j])
    k = i
    while k < len(h) - 1 and h[k] > half: k += 1
    xr = x[k - 1] + (half - h[k - 1]) * (x[k] - x[k - 1]) / (h[k] - h[k - 1])
    return xr - xl, x[i]

def local_max_near(E, h, e0, win):
    m = (E > e0 - win) & (E < e0 + win)
    idx = np.where(m)[0]
    best = None
    for i in idx:
        if 0 < i < len(h) - 1 and h[i] >= h[i - 1] and h[i] >= h[i + 1]:
            if best is None or h[i] > h[best]:
                best = i
    return best

d = fitz.open(sys.argv[1])
p = d[5]
drs = p.get_drawings()

# ---------- Fig 5(a): x axis 350.1 pt -> 1.62 eV, 517.3 pt -> 1.68 eV
xa0, xa1 = 350.1, 517.3
def Ea(xpt): return (1620 + (xpt - xa0) * 60.0 / (xa1 - xa0))  # meV
labels_a = [0, 50, 100, 150, 200, 250, 300]  # drawings 36..42 run bottom (0 K) to top (300 K)
print("Fig 5(a): Lorentz 'broadening of 2 meV'; energies in meV, heights in pt above far-wing baseline")
print(" T[K]  ZPL[meV]  FWHM  Stokes(dE,h)   antiStokes(dE,h)  AS/S   exp(-hw/kT) for hw=|dE_S|")
for T, dr in zip(labels_a, drs[36:43]):
    x, y = curve(dr)
    E = Ea(x)
    base = max(y[:10].max(), y[-10:].max())  # PDF y grows downward; wing level
    h = base - y
    w, xz = fwhm(E, h)
    hz = h.max()
    iS = local_max_near(E, h, xz - 14.5, 4)
    iA = local_max_near(E, h, xz + 14.5, 4)
    sS = f"{E[iS]-xz:6.2f},{h[iS]:5.2f}" if iS is not None else "   none    "
    sA = f"{E[iA]-xz:6.2f},{h[iA]:5.2f}" if iA is not None else "   none    "
    ratio = h[iA] / h[iS] if (iA is not None and iS is not None) else float('nan')
    hw = abs(E[iS] - xz) if iS is not None else 14.0
    th = math.exp(-hw / (KB * T)) if T > 0 else 0.0
    print(f" {T:4d}  {xz:8.2f}  {w:4.2f}  {sS}  {sA}  {ratio:5.3f}  {th:5.3f}   (ZPL height {hz:5.2f})")

# ---------- Fig 5(b): x axis 350.1 pt -> 1.50 eV, 512.7 pt -> 1.70 eV
xb0, xb1 = 350.1, 512.7
def Eb(xpt): return (1500 + (xpt - xb0) * 200.0 / (xb1 - xb0))
names = {0: "2K solid", 1: "40K solid", 3: "70K solid", 5: "140K solid", 7: "300K solid",
         2: "40K dashed", 4: "70K dashed", 6: "140K dashed", 8: "300K dashed"}
print()
print("Fig 5(b): 'Lorentz broadening of 5 meV' (solid); meV per pt =", 200.0 / (xb1 - xb0))
print(" curve        npts  ZPL[meV]  FWHM[meV]  local max on anti-Stokes side (dE, h/hZPL), min between ZPL and it")
for k in (0, 1, 3, 5, 7):
    x, y = curve(drs[k])
    E = Eb(x)
    base = y[-5:].max()  # high-energy far wing
    h = base - y
    w, xz = fwhm(E, h)
    hz = h.max()
    iA = local_max_near(E, h, xz + 14.0, 7)
    if iA is not None:
        m = (E > xz) & (E < E[iA])
        hmin = h[m].min()
        sA = f"dE={E[iA]-xz:5.2f}  h={h[iA]/hz:5.3f}  dip={hmin/hz:5.3f}  contrast={(h[iA]-hmin)/hz:6.4f}"
    else:
        # report shoulder: height at +14 meV
        j = int(np.argmin(abs(E - (xz + 14.0))))
        sA = f"none (h at +14 meV = {h[j]/hz:5.3f})"
    print(f" {names[k]:11s} {len(x):5d}  {xz:8.2f}  {w:6.2f}     {sA}")
