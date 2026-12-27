"""Extract the vector curves of Fig. 3 of arXiv:2003.02846v2 (page 7) and convert to (m_a [GeV], theta).

Usage: python digitize_fig3.py paper.pdf > fig3_digitized.tsv
Needs PyMuPDF (tested with 1.25.3). Axis calibration uses the major tick
positions of the figure: x decade 10^6 at 351.43 pt, 10^7 at 391.61 pt;
y decade 10^-9 at 561.40 pt, 10^-8 at 540.31 pt (log axes).
"""
import sys
import fitz

X6, X7 = 351.43, 391.61      # page x of m = 1e6, 1e7 GeV
Y9, Y8 = 561.40, 540.31      # page y of theta = 1e-9, 1e-8


def to_phys(x, y):
    lm = 6 + (x - X6) / (X7 - X6)
    lt = -9 + (Y9 - y) / (Y9 - Y8)
    return 10 ** lm, 10 ** lt


def pts(path):
    out = []
    for it in path["items"]:
        if it[0] == "l":
            out += [it[1], it[2]]
        elif it[0] == "c":
            out += [it[1], it[4]]
    seen, res = set(), []
    for p in out:
        k = (round(p.x, 3), round(p.y, 3))
        if k not in seen:
            seen.add(k)
            res.append(k)
    return res


doc = fitz.open(sys.argv[1])
page = doc[6]
names = {
    ((0.0, 0.0, 1.0), "[] 0"): "N1_solid_blue",
    ((0.0, 0.0, 1.0), "[ 2.2376474 2.2376474 ] 0"): "N10_dashed_blue",
}
print("curve\tx_pt\ty_pt\tm_GeV\ttheta")
for d in page.get_drawings():
    n = len(d["items"])
    col = d.get("color")
    fill = d.get("fill")
    key = None
    if n > 50 and (col, d.get("dashes")) in names:
        key = names[(col, d.get("dashes"))]
    elif n > 50 and fill is not None and abs(fill[0] - 0.75) < 1e-3:
        key = "purple_region_boundary"
    elif n > 50 and fill is not None and abs(fill[1] - 0.54) < 1e-3:
        key = "green_region_boundary"
    elif fill is not None and fill[0] == 1.0 and abs(fill[1] - 0.9487) < 1e-3:
        r = d["rect"]
        cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
        m, t = to_phys(cx, cy)
        print(f"star_center\t{cx:.3f}\t{cy:.3f}\t{m:.5g}\t{t:.5g}")
        continue
    if key is None:
        continue
    for x, y in pts(d):
        m, t = to_phys(x, y)
        print(f"{key}\t{x:.3f}\t{y:.3f}\t{m:.5g}\t{t:.5g}")
