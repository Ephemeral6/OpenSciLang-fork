"""Two scales for the vote-probability gap, using only the stored integer tables."""
from functools import lru_cache
from importlib.util import find_spec
from math import log10
from pathlib import Path
import csv
import sys
from PIL import Image, ImageDraw, ImageFont
from bound import read, profile, traces, END

NAVY, GREY, LIGHT = "#163049", "#405E72", "#DBE5EB"
UP, DOWN = "#006E65", "#AD461A"


@lru_cache(None)
def face(size, bold):
    f = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"
    return ImageFont.truetype(str(f/("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")), 2*size)


def chart(folder, tables, dst):
    # Images use the midpoint of intervals below the pixel resolution.
    ids, data = read(folder, 3)
    trace, _ = traces(profile(ids, data, 6, 5, 0), 1 << 120, END)
    points = [(2*b+1, (a+c)/(2*len(ids)*(1 << 120))) for b, (a, c) in enumerate(trace)]
    with (tables/"switch.csv").open(encoding="utf8") as f:
        for r in csv.DictReader(f):
            if r["bits"] == "120":
                assert trace[int(r["votes"])//2] == (int(r["nominal_lo"]), int(r["nominal_hi"]))
    im = Image.new("RGB", (2280, 1264), "white")
    d = ImageDraw.Draw(im)
    def loc(*s):
        return tuple(round(t*2) for t in s)
    def label(x, y, s, size=15, color=NAVY, bold=False, anchor="lm"):
        d.text(loc(x, y), s, font=face(size, bold), fill=color, anchor=anchor)
    def rule(x, y, a, b, color=LIGHT, width=1):
        d.line(loc(x, y, a, b), fill=color, width=2*width)
    def point(x, y, tone, r=5):
        d.ellipse(loc(x-r, y-r, x+r, y+r), fill=tone)
    label(38, 42, "Redrawing ten speakers can reverse the vote twice", 27, bold=True)
    label(39, 81, "Column origin 3   /   79 languages, equal weight   /   probability with six training speakers minus that with five", 16, GREY)
    rule(38, 109, 1102, 109)
    label(39, 142, "A    From one vote to the final switch", 17, bold=True)
    label(39, 171, "Gap in percentage points", 15, GREY)
    label(714, 142, "B    Near the second switch", 17, bold=True)
    label(714, 171, "Gap in probability × 10⁸", 15, GREY)
    X = lambda n: 87+551*log10(n)/log10(2*END+1)
    Y = lambda p: 395-154*p
    for p in (-.5, 0, .5, 1.0):
        rule(87, Y(p), 644, Y(p), GREY if not p else LIGHT)
        label(73, Y(p), f"{p:.1f}".replace("-", "−"), 14, GREY, anchor="rm")
    for n in (1, 5, 25, 125, 625, 3125, 15625, 55401):
        label(X(n), 496, f"{n:,}", 13, GREY, anchor="mm")
    label(367, 527, "Odd votes  ·  log scale", 15, GREY, anchor="mm")
    path = [v for a, p in points for v in loc(X(a), Y(100*p))]
    d.line(path, fill=UP, width=5)
    for a, p in points[:4]:
        point(X(a), Y(100*p), DOWN if p < 0 else UP)
    point(X(55401), Y(100*points[-1][1]), DOWN)
    label(200, 432, "5 : 5 leads at 1 and 3", 14, DOWN, True)
    label(143, 215, "6 : 4 leads from 5 to 55,399", 15, UP, True)
    label(592, 341, "See B", 14, GREY)
    xx = lambda j: 777+74*j
    yy = lambda p: 425-p*11
    for y in (-5, 0, 5, 10, 15, 20):
        rule(751, yy(y), 1105, yy(y), GREY if not y else LIGHT)
        label(740, yy(y), str(y).replace("-", "−"), 14, GREY, anchor="rm")
    for j, (n, p) in enumerate(points[-5:]):
        x, y = xx(j), yy(p*1e8)
        c = UP if p > 0 else DOWN
        rule(x, yy(0), x, y, c, 3)
        point(x, y, c)
        label(x, y-18 if p > 0 else y+20, f"{p*1e8:+.2f}".replace("-", "−"), 14, c, True, "mm")
        label(x, 496, f"{n:,}", 13, GREY, anchor="mm")
    label(926, 527, "Odd votes", 15, GREY, anchor="mm")
    d.rectangle(loc(38, 552, 1102, 611), fill="#F0F5F7")
    label(57, 581, "5 : 5 leads for every finite odd count from 55,401.", 17, DOWN, True)
    label(1083, 581, "Both rates tend to 57 / 79.", 17, NAVY, True, "rm")
    im.save(dst)


if __name__ == "__main__":
    chart(*map(Path, sys.argv[1:4]))
