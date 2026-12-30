"""Two-dimensional dominance example for a common increasing station rule."""
from pathlib import Path
from functools import lru_cache
from importlib.util import find_spec
import csv
import sys
from PIL import Image, ImageDraw, ImageFont

DARK = "#112C45"
SUB = "#465F75"
GRID = "#CDDCE4"
BLOCKED = "#577185"
OPEN = "#006960"
JAN = "#B13B17"
AREA = "#E3EDF2"


def data(path, stem):
    with (path/(stem+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def font(sz, bold):
    face = "DejaVuSans"+("-Bold" if bold else "")+".ttf"
    return ImageFont.truetype(str(Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"/face), sz*2)


def plot(root, dst):
    im = Image.new("RGB", (2304, 1470), "white")
    d = ImageDraw.Draw(im)
    def p(*a):
        return tuple(round(x*2) for x in a)
    def txt(x, y, v, size=15, color=DARK, bold=False, side="lm"):
        d.text(p(x, y), v, fill=color, font=font(size, bold), anchor=side)
    def line(a, color=GRID, width=1):
        d.line(p(*a), fill=color, width=2*width)
    def point(x, y, state):
        if state == "January":
            line((x-6, y-6, x+6, y+6), JAN, 3)
            line((x-6, y+6, x+6, y-6), JAN, 3)
        elif state == "blocked":
            d.ellipse(p(x-5, y-5, x+5, y+5), fill="white", outline=BLOCKED, width=4)
        else:
            d.ellipse(p(x-6, y-6, x+6, y+6), fill=OPEN)

    scores = [r for r in data(root, "scores") if r["pool"] == "eligible"]
    witness = [r for r in data(root, "witnesses") if r["pool"] == "eligible" and r["axes"] == "B+D"]
    top1, top2 = [max(int(r[k]) for r in witness) for k in ("first", "second")]
    w = next(r for r in witness if int(r["first"]) == top1 and int(r["second"]) == top2)
    xy = lambda row: (float(row["B"]), float(row["D"]))
    veto = [xy(r) for r in scores if r["month"] == "2016-01" and r["station"] in w["unflagged"].split()]
    assert len(witness) == 35 and len(veto) == 4
    txt(41, 43, "How many December stations could still signal?", 27, bold=True)
    txt(42, 82, "Keep at least four of seven stations silent in January 2016. Use one rule that increases with both scores.", 16, SUB)
    line((42, 109, 1109, 109))
    for j, (date, label) in enumerate([("2015-12", "December 2015"), ("2019-12", "December 2019")]):
        x0 = 92+j*550
        X = lambda a: x0+70*(a+2.25)
        Y = lambda b: 527-47*(b+2.3)
        part = [r for r in scores if r["month"] == date]
        txt(x0, 145, label, 20, DARK, True)
        txt(x0, 179, "D   ·   three-month slowdown / 3   (m/s)", 15, SUB)
        for a, b in veto:
            d.rectangle(p(x0, Y(b), X(a), Y(-2.3)), fill=AREA)
        for y in range(-2, 5):
            line((x0, Y(y), X(4.3), Y(y)))
            txt(x0-10, Y(y), str(y).replace("-", "−"), 14, SUB, side="rm")
        for x in range(-2, 5):
            line((X(x), Y(-2.3), X(x), Y(4.7)))
            txt(X(x), 546, str(x).replace("-", "−"), 14, SUB, side="mm")
        txt(x0+222, 575, "B   ·   flank minimum minus 40 hPa wind   (m/s)", 15, SUB, side="mm")
        stair = sorted((a,b) for a,b in veto if not any(x > a and y >= b for x,y in veto))
        xx = x0
        for i, (a,b) in enumerate(stair):
            line((xx,Y(b),X(a),Y(b)), BLOCKED, 2)
            yy = stair[i+1][1] if i+1 < len(stair) else -2.3
            line((X(a),Y(b),X(a),Y(yy)), BLOCKED, 2)
            xx = X(a)
        count = 0
        for row in part:
            x, y = xy(row)
            blocked = any(x <= a and y <= b for a,b in veto)
            count += int(not blocked)
            point(X(x), Y(y), "blocked" if blocked else "open")
        assert count == [top1, top2][j]
        for a,b in veto:
            point(X(a),Y(b),"January")
        txt(x0+454, 145, f"At most {count}/{len(part)}   ·   need {len(part)//2+1}", 16, OPEN, True, "rm")
    for x, state, v in [(65, "January", "Four silent January stations"),
                        (454, "blocked", "Forced silent in December"),
                        (836, "open", "Can still signal in December")]:
        point(x, 620, state)
        txt(x+17, 620, v, 15)
    d.rectangle(p(42, 654, 1110, 709), fill="#F1F6F8")
    txt(60, 682, "Shading covers every point at or below one of the four crosses on both axes.", 16, DARK)
    txt(1091, 682, "All 35 choices checked", 15, SUB, True, "rm")
    im.save(dst)


if __name__ == "__main__":
    plot(Path(sys.argv[1]), Path(sys.argv[2]))
