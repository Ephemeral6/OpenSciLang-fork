"""Draw the conditional allocation results using Pillow."""
from pathlib import Path
from functools import lru_cache
from importlib.util import find_spec
import csv
import sys
from PIL import Image, ImageDraw, ImageFont

DARK = "#132D3E"
SOFT = "#466074"
LINE = "#DCE5EB"
A, B, C = "#A7421B", "#006F65", "#4D4499"
TINT = "#E9F6F3"


def read(folder, name):
    with (folder/(name+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def font(sz, bold):
    name = "DejaVuSans" + ("-Bold" if bold else "") + ".ttf"
    root = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"
    return ImageFont.truetype(str(root/name), 2*sz)


def draw(folder, dst):
    im = Image.new("RGB", (2240, 1512), "white")
    d = ImageDraw.Draw(im)
    def box(*coords):
        return tuple(round(2*t) for t in coords)
    def text(x, y, s, size=15, color=DARK, bold=False, align="lm"):
        d.text(box(x, y), s, anchor=align, font=font(size, bold), fill=color)
    def line(points, color=LINE, width=1):
        d.line(box(*points), fill=color, width=width*2)
    def dot(x, y, color, shape=0):
        if shape == 0:
            d.ellipse(box(x-5, y-5, x+5, y+5), fill=color)
        elif shape == 1:
            d.rectangle(box(x-5, y-5, x+5, y+5), fill=color)
        else:
            d.polygon(box(x-6, y+5, x+6, y+5, x, y-6), fill=color)
    def neg(x):
        return f"{x:+.3f}".replace("-", "−")

    data = {(int(a["origin"]), int(a["m"])): a for a in read(folder, "votes")}
    one = {int(a["m"]): a for a in read(folder, "averages")
           if a["origin"] == "1" and a["group"] == "all"}
    def score(o, m, label):
        return 100*float(one[m]["p_both"] if label == "v1" and o == 1 else data[o, m][label])
    def gap(o, z):
        return score(o, 6, "v"+str(z))-score(o, 5, "v"+str(z))

    text(38, 40, "Ten speakers, two colour-prediction tasks", 27, DARK, True)
    text(39, 78, "79 languages weighted equally  /  same roster throughout each vote  /  assignments drawn with replacement", 16, SOFT)
    line([39, 106, 1080, 106])
    text(40, 139, "A    How often does the vote pass?", 18, DARK, True)
    text(40, 168, "Column origin 1   •   probability in %", 15, SOFT)
    text(595, 139, "B    Advantage of training on six", 18, DARK, True)
    text(595, 168, "Six minus five   •   percentage points", 15, SOFT)

    tx = lambda m: 90+(m-2)*68
    ty = lambda y: 468-(y-40)*7.4
    for r in range(40, 76, 5):
        line([84, ty(r), 510, ty(r)])
        text(70, ty(r), str(r), 14, SOFT, align="rm")
    for m in range(2, 9):
        text(tx(m), 491, str(m), 15, DARK, m in [5, 6], "mm")
    text(296, 523, "Training speakers  (test = 10 − train)", 15, SOFT, align="mm")
    labels = [("v1", "One draw", A), ("v5", "Five draws", B), ("strict", "Strict majority of all splits", C)]
    for j, (key, label, col) in enumerate(labels):
        coords = [(tx(m), ty(score(1, m, key))) for m in range(2, 9)]
        dots = [(x, y) for x, y in coords]
        line([t for xy in coords for t in xy], col, 2)
        for x, y in dots:
            dot(x, y, col, j)
        xx = [53, 180, 309][j]
        dot(xx, 559, col, j)
        text(xx+12, 559, label, 14, col)

    ux = lambda z: 660+(z-1)*49
    uy = lambda y: 357-165*y
    d.rectangle(box(ux(5)-34, 201, 1081, 470), fill=TINT)
    for y in (-0.6, -0.3, 0, 0.3, 0.6, 0.9):
        line([635, uy(y), 1081, uy(y)], SOFT if y == 0 else LINE)
        text(624, uy(y), f"{y:.1f}".replace("-", "−"), 14, SOFT, align="rm")
    text(965, 220, "6 : 4 leads", 14, B, True, "mm")
    text(733, 453, "5 : 5 leads", 14, A, True, "mm")
    for z in [1, 3, 5, 7, 9]:
        text(ux(z), 491, str(z), 15, DARK, z == 5, "mm")
        lo, hi = min(gap(o, z) for o in range(1, 5)), max(gap(o, z) for o in range(1, 5))
        for y in [lo, hi]:
            line([ux(z)-7, uy(y), ux(z)+7, uy(y)], SOFT, 2)
        line([ux(z), uy(lo), ux(z), uy(hi)], SOFT, 2)
        for o in [2, 3, 4]:
            d.ellipse(box(ux(z)-3, uy(gap(o,z))-3, ux(z)+3, uy(gap(o,z))+3),
                      fill="white", outline=SOFT, width=3)
        dot(ux(z), uy(gap(1, z)), DARK)
    text(850, 523, "Independent draws of roles on the same ten", 15, SOFT, align="mm")
    dot(625, 559, DARK)
    text(640, 559, "Origin 1", 14, DARK)
    line([748, 559, 782, 559], SOFT, 2)
    text(797, 559, "Range across four column origins", 14, SOFT)

    d.rectangle(box(39, 592, 1081, 721), fill="#F1F5F7")
    text(58, 620, "Guaranteed gap for every odd number of draws from five onward", 17, DARK, True)
    text(58, 650, "Lower bound against the best competing allocation, in percentage points, after allowing all flagged labels to flip.", 14, SOFT)
    margins = read(folder, "margins")
    for o in range(1, 5):
        value = min(float(a["safe"]) for a in margins if int(a["origin"]) == o)
        # Round down in percentage points, well below the printed precision.
        lower = int(value*100*1000)/1000
        text(60+256*(o-1), 689, "Origin "+str(o), 15, SOFT)
        text(148+256*(o-1), 689, neg(lower), 19, B, True)
    im.save(dst)


if __name__ == "__main__":
    draw(Path(sys.argv[1]), Path(sys.argv[2]))
