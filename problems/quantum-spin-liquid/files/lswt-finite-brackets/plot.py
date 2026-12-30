"""Plot interval centres only. Run with Pillow and the DejaVu fonts from Matplotlib."""
from functools import lru_cache
from importlib.util import find_spec
from pathlib import Path
from math import log10
import csv
import sys
from PIL import Image, ImageDraw, ImageFont

INK, SUB, GRID = "#12283B", "#476578", "#D6E3EA"
N, C = "#006B68", "#A54114"
PALE = "#EFF5F7"


def read(folder, name):
    with (folder/(name+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def centre(s):
    return float(s.split()[0].strip("[]"))


@lru_cache(None)
def font(size, bold):
    face = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    path = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"/face
    return ImageFont.truetype(str(path), size*2)


def render(folder, dst):
    im = Image.new("RGB", (2240, 1620), "white")
    d = ImageDraw.Draw(im)

    def text(x, y, label, size=15, color=INK, bold=False, align="lm"):
        d.text((2*x, 2*y), label, font=font(size, bold), fill=color, anchor=align)

    def path(coords, color=GRID, width=1):
        d.line([(round(2*x), round(2*y)) for x, y in coords], width=2*width, fill=color)

    def data(coords, color, square=False):
        if not square:
            path(coords, color, 2)
        else:
            for (x, y), (u, v) in zip(coords, coords[1:]):
                steps = max(1, int(((x-u)**2+(y-v)**2)**0.5/9))
                for j in range(steps):
                    path([(x+(u-x)*a/steps, y+(v-y)*a/steps) for a in (j, j+0.60)], color, 2)
        for x, y in coords:
            box = (2*x-8, 2*y-8, 2*x+8, 2*y+8)
            if square:
                d.rectangle(box, fill="white", outline=color, width=4)
            else:
                d.ellipse(box, fill=color)

    def axes(x, y, ys, ticks, xlimits, label):
        tx = lambda t: x+409*(t-xlimits[0])/(xlimits[1]-xlimits[0])
        ty = lambda t: y+196*(t-ys[0])/(ys[-1]-ys[0])
        for r in ys:
            path([(x, ty(r)), (x+409, ty(r))])
            text(x-13, ty(r), str(r).replace("-", "−"), 14, SUB, align="rm")
        for t, v in ticks:
            text(tx(t), y+214, v, 14, SUB, align="mm")
        text(x+205, y+242, label, 15, SUB, align="mm")
        return tx, ty

    roots, checks = read(folder, "roots"), read(folder, "next")
    text(40, 41, "How close are the spin-wave zeros to g = ½?", 28, bold=True)
    text(41, 77, "Infinite square lattice     /     zero temperature     /     linear spin-wave theory", 16, SUB)
    d.rectangle((78, 208, 2162, 296), fill=PALE)
    text(54, 126, "Distance from ½ at zero magnetization  ·  log₁₀ |g − ½|", 17, bold=True)
    text(1065, 126, "Separate vertical scales", 15, SUB, align="rm")
    for index, (side, color) in enumerate([("N", N), ("C", C)]):
        x = 105+530*index
        text(x, 179, "Néel  ·  g < ½" if not index else "Collinear  ·  g > ½", 18, color, True)
        ys = [0, -5, -10, -15, -20] if not index else [0, -70, -140, -210, -280]
        ticks = [(log10(a), str(a)) for a in [0.5, 1, 2, 5, 10, 20, 50, 100]]
        X, Y = axes(x, 206, ys, ticks, (log10(0.5), 2), "Spin S  ·  log scale")
        seq = [r for r in roots if r["side"] == side]
        data([(X(log10(int(r["twice_spin"])/2)), Y(log10(centre(r["distance"])))) for r in seq], color)
        note = "1.92 × 10⁻¹⁹" if side == "N" else "2.30 × 10⁻²⁷⁴"
        text(x+395, 391, note, 15, color, True, "rm")
    d.rectangle((78, 944, 2162, 1032), fill=PALE)
    text(54, 494, "Error in the loss expansion  ·  log₁₀ |residual|", 17, bold=True)
    data([(659, 494), (693, 494)], SUB, True)
    text(706, 494, "Earlier terms", 15, SUB)
    data([(861, 494), (895, 494)], INK)
    text(908, 494, "One more term", 15)
    for index, (side, color) in enumerate([("N", N), ("C", C)]):
        x = 105+530*index
        ticks = [(t, str(t)) for t in [2, 4, 6, 8, 12, 16, 20]]
        X, Y = axes(x, 543, [0, -20, -40, -60, -80], ticks, (2, 20), "−log₁₀ |g − ½|")
        for name, col, square in [("parent_residual", SUB, True), ("new_residual", color, False)]:
            data([(X(-log10(float(r["e"]))), Y(log10(abs(centre(r[name])))))
                  for r in checks if r["side"] == side], col, square)
    im.save(dst)


if __name__ == "__main__":
    render(Path(sys.argv[1]), Path(sys.argv[2]))
