import sys
from PIL import Image
import numpy as np
im = np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int)
blue = (im[:, :, 2] - im[:, :, 0] > 25)
grey = (abs(im[:, :, 0] - im[:, :, 1]) < 8) & (abs(im[:, :, 1] - im[:, :, 2]) < 8) & (im[:, :, 0] < 235)
def panel(x0, x1, groups, top_val, names):
    # gridlines: rows with many grey pixels in gaps between groups (use x range of plot)
    rows = [y for y in range(im.shape[0]) if grey[y, x0:x1].sum() > 0.3 * (x1 - x0)]
    # merge consecutive rows
    lines = []
    for y in rows:
        if lines and y - lines[-1][-1] <= 1: lines[-1].append(y)
        else: lines.append([y])
    ys = [sum(l) / len(l) for l in lines]
    n = len(ys)
    print('gridlines', n, [round(v, 1) for v in ys])
    y0, y1 = ys[-1], ys[0]  # bottom=0, top=top_val
    out = {}
    for g, (a, b) in zip(names, groups):
        wbar = (b - a + 1) / 5
        vals = []
        for k in range(5):
            xs = range(int(a + k * wbar + wbar * 0.3), int(a + (k + 1) * wbar - wbar * 0.3))
            tops = []
            for x in xs:
                y = int(round(y0)) - 2
                while y > 0 and (blue[y, x] or grey[y, x] and blue[y - 1, x]):
                    y -= 1
                tops.append(y + 1)
            t = np.median(tops)
            vals.append(float(round((y0 - t) / (y0 - y1) * top_val, 3)))
        out[g] = vals
        print(g, vals, '(Gint, Rraw, R, S, GRS)')
    return out
months = ['Dec2018', 'Apr2019', 'Jul2019']
print('CC panel'); panel(40, 510, [(46, 180), (207, 341), (369, 503)], 1.0, months)
print('RRSE panel'); panel(650, 1120, [(656, 790), (817, 951), (979, 1113)], 1.4, months)
