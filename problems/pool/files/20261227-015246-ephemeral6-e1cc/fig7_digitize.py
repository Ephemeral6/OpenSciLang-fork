"""Read-off of Fig. 7 (raster) of Kang et al. 2017: locate marker blobs by colour,
convert to data coordinates and match each Table-3 row (U, P) to the nearest blob of its colour.
Result is a figure reading (pixel-level), not an exact value."""
import sys, json, math
import numpy as np
from PIL import Image
from scipy import ndimage
img = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
rows = json.load(open(sys.argv[2]))
X0, X16, Y0, Y16 = 167.5, 1356.5, 905.5, 33.5
def to_data(px, py): return 16*(px-X0)/(X16-X0), 16*(Y0-py)/(Y0-Y16)
r, g, b = img[..., 0], img[..., 1], img[..., 2]
masks = {
  'black': (r < 90) & (g < 90) & (b < 90),
  'blue':  (b > 160) & (r < 90) & (g < 90),
  'red':   (r > 160) & (g < 90) & (b < 90),
}
# plot area only, exclude legend box (upper-left) and frame
area = np.zeros(r.shape, bool); area[40:900, 175:1350] = True
area[40:520, 175:245] = False; area[40:270, 560:625] = False   # legend marker columns; legend text removed by opening+size filter
blobs = {}
for k, m in masks.items():
    m = ndimage.binary_opening(m & area, iterations=3)   # removes thin lines / error bars
    lab, n = ndimage.label(m)
    cs = ndimage.center_of_mass(m, lab, range(1, n+1))
    sz = ndimage.sum(m, lab, range(1, n+1))
    blobs[k] = [to_data(c[1], c[0]) for c, s in zip(cs, sz) if s > 150]
    print(k, len(blobs[k]))
D, L, t = 0.06, 0.05, 0.001
def P_of(H, N, dT):
    Ra = 9.81*0.0033*dT*H**3/(1.6e-5*2.23e-5)
    s = math.pi*(H+D)/N - t
    return 0.801*(Ra*math.pi*H*(H+D)/(L*H))**0.213/(1+0.146*(s/H)**-1.33)*(L/H)**0.376
colour = {0.01: 'black', 0.02: 'blue', 0.03: 'red'}
res = []
for i, row in enumerate(rows, 1):
    H, N, q, dT, dTe, R, Re, U, Ue = row
    P = P_of(H, N, dT)
    cand = blobs[colour[H]]
    if not cand: continue
    bx, by = min(cand, key=lambda c: math.hypot(c[0]-U, c[1]-P))
    dist = math.hypot(bx-U, by-P)
    res.append((i, H, N, U, P, bx, by, dist))
ok = [x for x in res if x[7] < 0.15]
print("rows matched within 0.15 Nu units:", len(ok), "of", len(res))
for x in res:
    if x[0] in (16, 17, 22, 23, 24, 31, 32, 33, 64, 72):
        print("row %2d H=%.2f N=%2d U=%.2f P=%.3f | blob (%.2f, %.2f) dist %.3f  blob y/x-1 = %+.1f%%" % (*x, 100*(x[6]/x[5]-1)))
print("unmatched (dist>=0.15):", [(x[0], round(x[7],2)) for x in res if x[7] >= 0.15])
ds = sorted(x[7] for x in ok)
print("matched: median dist %.3f, max %.3f Nu units" % (ds[len(ds)//2], ds[-1]))
