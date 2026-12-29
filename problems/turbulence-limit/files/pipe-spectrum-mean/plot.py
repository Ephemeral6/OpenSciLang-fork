"""Render an original chart of the numerical summaries. No paper artwork."""
import csv
from importlib.util import find_spec
from pathlib import Path
import sys
from PIL import Image, ImageDraw, ImageFont

INK, GREY = "#182E43", "#455D74"
AQUA, ORANGE, FAINT = "#006A6F", "#AB441B", "#DBE6EC"
BG, WHITE = "#F2F7FA", "#FFFFFF"


def rows(root, name):
    with (root/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def canvas(width, height):
    image = Image.new("RGB", (2*width, 2*height), WHITE)
    d = ImageDraw.Draw(image)
    def xy(points):
        return tuple(round(t*2) for t in points)
    def text(x, y, s, size=16, color=INK, bold=False, anchor="lm"):
        font = "DejaVuSans"+("-Bold" if bold else "")+".ttf"
        face = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"/font
        d.text(xy((x,y)), s, fill=color, font=ImageFont.truetype(str(face), size*2), anchor=anchor)
    def line(points, color=FAINT, width=1):
        d.line(xy(points), fill=color, width=width*2)
    def dot(x,y,rad,color):
        d.ellipse(xy((x-rad,y-rad,x+rad,y+rad)), fill=color)
    def rect(points, color):
        d.rectangle(xy(points), fill=color)
    return image, text, line, dot, rect


def draw(folder):
    fig, txt, line, point, box = canvas(1030, 536)
    txt(32, 33, "What changes when the two pipe spectra share a scale?", 24, INK, True)
    txt(32, 68, "Axial velocity variance in wall units   /   All wave numbers, including zero", 16, GREY)
    txt(32, 110, "A    Spectral gap at Reτ ≈ 998", 18, INK, True)
    txt(535, 110, "B    Peak minus profile peak", 18, INK, True)
    xa, ya = lambda x: 92+x*373, lambda y: 393-y*1700
    for i in range(5):
        x, y = xa(i/4), ya(i*0.035)
        line((92, y, 465, y))
        txt(80, y, f"{i*0.035:.3f}", 14, GREY, anchor="rm")
        txt(x, 412, f"{i/4:g}", 14, GREY, anchor="mm")
    txt(278, 443, "Distance from the wall, y/R", 15, GREY, anchor="mm")
    pts = [r for r in rows(folder, "profiles") if r["case"]=="1K"]
    xy = [(xa(1-float(v["r"])), ya(float(v["D"]))) for v in pts]
    line(tuple(x for p in xy for x in p), AQUA, 3)
    for i, v in enumerate(pts):
        if i % (5 if i<70 else 14):
            continue
        x, y = xa(1-float(v["r"])), ya(float(v["D_pred"]))
        point(x, y, 4, ORANGE)
        point(x, y, 2, WHITE)
    line((45, 485, 70, 485), AQUA, 3)
    txt(79, 485, "θ sum − scaled z sum", 14, INK)
    point(269, 485, 4, ORANGE)
    point(269, 485, 2, WHITE)
    txt(281, 485, "From mean velocity", 14, INK)
    m = {(v["case"], v["method"]):float(v["quad"]) for v in rows(folder, "peaks")}
    xb = lambda x: 813+x*1600
    for ix in [-10, -5, 0, 5, 10]:
        x = xb(ix/100)
        line((x, 142, x, 393), GREY if ix==0 else FAINT, 2 if ix==0 else 1)
        txt(x, 412, f"{ix/100:+.2f}" if ix else "0", 14, GREY, anchor="mm")
    for i, rec in enumerate(rows(folder, "checks")):
        y, c = 164+i*51, rec["case"]
        txt(603, y, rec["ReTau_table"], 15, INK, True, "rm")
        x1, x2, x3 = [xb(m[c,k]-m[c,"profile"]) for k in ("axial","theta","axial_scaled")]
        line((x1, y, x2, y), "#97A8B2", 2)
        box((x1-5,y-5,x1+5,y+5),GREY)
        point(x2,y,6,ORANGE)
        point(x2,y,3,WHITE)
        point(x3, y, 6, AQUA)
    txt(784, 443, "Three-point peak difference", 15, GREY, anchor="mm")
    box((560,480,570,490),GREY)
    txt(580,485,"Raw z",14)
    point(711,485,6,ORANGE)
    point(711,485,3,WHITE)
    txt(725,485,"Raw θ",14)
    point(854,485,6,AQUA)
    txt(868,485,"Scaled z",14)
    txt(559, 137, "Reτ", 12, GREY, True)
    return fig


if __name__ == "__main__":
    draw(Path(sys.argv[1])).save(sys.argv[2])
