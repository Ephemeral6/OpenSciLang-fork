# Independent re-check of Yang et al. (2019) Sustainability 11:5148, Eq. (1), Fig. 5 (GWP), Fig. 9a/9b,
# plus Hou et al. (2022) Front. Energy Res. 10:973487 Table 2 interpolation.
# Usage: python -I verify_mpb.py g009.png g005.png   (full-size PNGs from mdpi-res.com, 3570x2296 and 3608x2535)
import sys
import numpy as np
from PIL import Image

def load(p): return np.asarray(Image.open(p).convert('RGB')).astype(int)
def isG(p): return p[1] > 140 and p[0] < 150 and p[2] < 100 and p[1] - p[0] > 40
def isB(p): return p[2] > 150 and p[0] < 110 and p[2] - p[0] > 80
def isY(p): return p[0] > 220 and p[1] > 150 and p[2] < 80
def isO(p): return p[0] > 200 and 90 < p[1] < 170 and p[2] < 100
def isGray(p): return abs(p[0] - p[1]) < 6 and abs(p[1] - p[2]) < 6 and 150 < p[0] < 180
def extent(im, x, y0, y1, test):
    ys = [y for y in range(y0, y1) if all(test(im[y, xx]) for xx in (x - 3, x, x + 3))]
    return (min(ys), max(ys)) if ys else None
def gridrows(im, x0, x1, y0, y1):
    sub = im[y0:y1, x0:x1]; r, g, b = sub[..., 0], sub[..., 1], sub[..., 2]
    m = (np.abs(r - g) < 8) & (np.abs(g - b) < 8) & (r > 180) & (r < 235)
    rows = [y + y0 for y in range(sub.shape[0]) if m[y - 0].sum() > 0.25 * (x1 - x0)]
    out = []
    for y in rows:
        if out and y - out[-1][-1] <= 1: out[-1].append(y)
        else: out.append([y])
    return [float(np.mean(v)) for v in out]

T1 = {'LIB': dict(Cn=37.44, T=300, ec=0.8292, ed=0.7665), 'LIPB': dict(Cn=37.0, T=500, ec=0.7844, ed=0.8721)}
print('A. Eq.(1) as printed, DoD = 80, Table 1 inputs; Sec. 3.1.1 reports LIB 3.94, LIPB 5.76 kWh')
for k, rep in (('LIB', 3.94), ('LIPB', 5.76)):
    p = T1[k]; a = (1 - p['ec']) / p['ec']
    E = (a + 1 - p['ed']) * p['Cn'] * 80 * p['T'] / 100 / 1000
    print('  %-4s %.3f kWh (%+.2f%%)' % (k, E, 100 * (E / rep - 1)))

im = load(sys.argv[1])
# --- Fig. 9a: axis from gridlines (155 ... -5 %) ---
gl = [y for y in gridrows(im, 320, 1390, 0, 1000) if 80 < y < 815]
gl = [y for y in gl if abs(y - 785) > 3]            # drop zero axis line
gv = np.arange(155, -6, -20)[:len(gl)]
A_, B_ = np.polyfit(gl, gv, 1); f = lambda y: A_ * y + B_
print('B. Fig.9a gridlines', [round(v, 1) for v in gl], 'max fit resid %.2f pt' % np.max(np.abs(gv - f(np.array(gl)))))
xs = {'LIB half': 388, 'LIPB half': 573, 'LIB init': 756, 'LIPB init': 941, 'LIB dbl': 1124, 'LIPB dbl': 1309}
R = {}
for k, x in xs.items():
    g, b, y = extent(im, x, 60, 800, isG), extent(im, x, 60, 800, isB), extent(im, x, 784, 810, isY)
    top, use, rec = f(g[0] - 0.5), f(b[0] - 0.5), f(y[1] + 0.5)
    R[k] = dict(use=use, prod=top - use, rec=rec, net=top + rec)
    print('  %-9s gross %6.1f use %5.1f prod %5.1f rec %5.1f net %6.1f' % (k, top, use, top - use, rec, top + rec))
print('  model: use per FU fixed, production + recycling scale with T0/T (initial bars calibrate)')
for bat in ('LIB', 'LIPB'):
    i = R[bat + ' init']
    for lab, s in (('half', 2.0), ('dbl', 0.5)):
        m = i['use'] + s * (i['prod'] + i['rec']); r = R[bat + ' ' + lab]['net']
        print('  %-4s %-4s read net %6.1f model %6.1f diff %+6.1f | read/init %.3f model/init %.3f'
              % (bat, lab, r, m, r - m, r / i['net'], m / i['net']))
# --- Fig. 9b: markers at x for -10 %, 0 %, +10 % ---
v = lambda y: 1.7 - (y - 87.0) * 1.2 / (876.5 - 87.0)   # gridlines 1.7 @ row 87.0, 0.5 @ row 876.5
print('C. Fig.9b endpoints (eta_d +/-10 percentage points); model per Wh delivered = Cn*0.8*T*eta_d')
for bat, test in (('LIB', lambda p: p[2] > 180 and p[0] < 130 and p[2] - p[0] > 80), ('LIPB', isO)):
    pts = []
    for x in (2136, 2774, 3412):
        ys = [y for y in range(100, 950) if test(im[y, x])]
        pts.append(v(float(np.mean(ys))))
    p = T1[bat]; i = R[bat + ' init']; U0, G0 = i['use'], i['net']; N0 = G0 - U0
    a = (1 - p['ec']) / p['ec']; u = lambda ed: (a + 1 - ed) / ed
    mdl = lambda ed: (N0 * p['ed'] / ed + U0 * u(ed) / u(p['ed'])) / G0
    lo, hi = mdl(p['ed'] - 0.1), mdl(p['ed'] + 0.1)
    print('  %-4s read %.3f/%.3f/%.3f ratios %.3f %.3f | model %.3f %.3f | diff %+.3f %+.3f'
          % (bat, pts[0], pts[1], pts[2], pts[0] / pts[1], pts[2] / pts[1], lo, hi, pts[0] / pts[1] - lo, pts[2] / pts[1] - hi))
# --- Fig. 5 GWP column ---
im5 = load(sys.argv[2])
ga = [y for y in gridrows(im5, 320, 3000, 0, 800)]
gb = [y for y in gridrows(im5, 320, 3000, 900, 2100)]
print('D. Fig.5 gridlines (a)', [round(x, 1) for x in ga], '(b)', [round(x, 1) for x in gb])
def colx(im, y, test, x0, x1):
    xs_ = [x for x in range(x0, x1) if test(im[y, x])]
    return int(np.median(xs_))
xl = colx(im5, 300, isO, 320, 420); xg = colx(im5, 600, isGray, 400, 560)
lib_top = extent(im5, xl, 30, 790, isO)[0]; lipb_top = extent(im5, xg, 30, 790, isGray)[0]
a0, a100 = ga[-1], ga[1]   # rows of 0 % and 100 % gridlines in panel (a)
ratio = (a0 - (lipb_top - 0.5)) / (a0 - (lib_top - 0.5))
xb_lib = colx(im5, 1500, isB, 320, 420); xb_lipb = colx(im5, 1500, isB, 420, 560)
b0, b100 = gb[6], gb[1]   # rows of 0 % and 100 % gridlines in panel (b)
use_lib = (b0 - (extent(im5, xb_lib, 900, 1745, isB)[0] - 0.5)) / (b0 - b100) * 100
use_lipb = (b0 - (extent(im5, xb_lipb, 900, 1745, isB)[0] - 0.5)) / (b0 - b100) * 100
print('  GWP LIPB/LIB total %.3f ; use share LIB %.1f%% LIPB %.1f%% ; LIPB/LIB use-phase GWP %.3f' % (ratio, use_lib, use_lipb, ratio * use_lipb / use_lib))
ul = {k: ((1 - p['ec']) / p['ec'] + 1 - p['ed']) / p['ed'] for k, p in T1.items()}
print('  Eq.(1) loss per Wh delivered LIB %.4f LIPB %.4f ratio %.3f' % (ul['LIB'], ul['LIPB'], ul['LIPB'] / ul['LIB']))
# --- Hou et al. 2022 Table 2 ---
hou = {'30Q': (3.0, [(1, 2.6272), (50, 2.5428), (100, 2.455), (150, 2.400), (200, 2.3665), (250, 2.3126), (300, 2.2711),
                     (350, 2.2085), (400, 2.0446), (450, 1.7985), (500, 1.6012), (550, 1.3195), (600, 0.8187)]),
       '50G': (4.8, [(1, 4.2679), (50, 4.2286), (100, 4.1744), (150, 4.0891), (200, 4.0113), (250, 3.9346), (300, 3.7252),
                     (350, 3.618), (400, 3.4032), (450, 2.6421), (500, 1.636)])}
def cross(rows, thr):
    for (n0, c0), (n1, c1) in zip(rows, rows[1:]):
        if c0 >= thr > c1: return n0 + (c0 - thr) / (c0 - c1) * (n1 - n0)
print('E. Hou 2022 Table 2: cycle at 80 % of reference capacity (linear interpolation)')
for c, (nom, rows) in hou.items():
    print('  %s first-cycle ref %.4f Ah -> %.2f ; nominal %.1f Ah -> %.2f' % (c, rows[0][1], cross(rows, 0.8 * rows[0][1]), nom, cross(rows, 0.8 * nom)))
