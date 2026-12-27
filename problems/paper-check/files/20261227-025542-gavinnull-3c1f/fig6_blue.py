"""Read blue (QE) squares in Fig. 6 of Johansson et al. 2022 (AIP JPEG, 700x644 px).

Calibration (found from the image): left-frame y ticks at rows 539 (0 K), 411/412 (20 K),
283 (40 K), 27 (80 K) -> T = (539 - y)/6.4; vertical P = 0 line at column 330.5,
the -20 GPa squares centred at column 99 -> P = (x - 330.5)/11.575.
A filled square = block of rows with >= 9 blue pixels in a 15-px window; an open
square = two such edge rows about 11-13 px apart with few blue pixels between.
"""
import sys
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
r, g, b = a[..., 0], a[..., 1], a[..., 2]
blue = (b > 170) & (r < 110) & (g < 110)
def T(y):
    return (539.0 - y) / 6.4

for P in range(-20, 30, 5):
    xc = int(round(330.5 + 11.575 * P))
    win = blue[:, xc - 7: xc + 8]
    cnt = win.sum(axis=1)
    rows = [y for y in range(0, 551) if cnt[y] >= 9]
    # group contiguous rows
    groups = []
    for y in rows:
        if groups and y - groups[-1][-1] <= 1:
            groups[-1].append(y)
        else:
            groups.append([y])
    out = []
    used = set()
    for i, gp in enumerate(groups):
        if i in used:
            continue
        if len(gp) >= 8:  # filled square
            yc = (gp[0] + gp[-1]) / 2
            out.append(("filled", yc, gp[0], gp[-1]))
        else:  # look for partner edge 10-14 rows below
            for j in range(i + 1, len(groups)):
                d = groups[j][0] - gp[-1]
                if 9 <= d <= 14 and len(groups[j]) < 8:
                    yc = (gp[0] + groups[j][-1]) / 2
                    out.append(("open", yc, gp[0], groups[j][-1]))
                    used.add(j)
                    break
            else:
                out.append(("edge?", (gp[0] + gp[-1]) / 2, gp[0], gp[-1]))
    desc = "; ".join(f"{k} y={yc:.1f} ({y0}-{y1}) T={T(yc):.2f} K" for k, yc, y0, y1 in out)
    print(f"P={P:+d} GPa x={xc}: {desc}")
