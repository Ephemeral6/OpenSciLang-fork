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

def main(root, dest):
    img, t, line, dot, rect = canvas(1100, 622)
    d = [r for r in rows(root, "comparisons") if r["fit"]=="other5"]
    def get(c, lab):
        return next(x for x in d if x["case"]==c and x["test"]==lab)
    t(46,41,"Can the lower-Reynolds-number fits predict case G?",29,bold=True)
    t(47,84,"Each coefficient is averaged over five other snapshots. The predictor uses velocity from the test case.",18,GREY)
    t(47,147,"A   Power removed in each test case",19,bold=True)
    t(637,147,"B   Case G by mode count",19,bold=True)
    rect((40,425,529,470), BG)
    for j in range(0,101,25):
        x = 109+3.72*j
        line((x,195,x,470))
        t(x,493,str(j)+"%",14,GREY,anchor="mm")
    for k, c in enumerate("BCDEFG"):
        y = 216+46*k
        t(63,y,c,17,INK,True)
        a, b = [float(get(c,j+"4")["reduction"])*100 for j in ("theta","z")]
        for v, off, color in ((a,-6,AQUA),(b,6,ORANGE)):
            x = 109+3.72*v
            line((109,y+off,x,y+off),color,3)
            dot(x,y+off,5,color)
            t(x+11,y+off,f"{v:.1f}",12,color,True)
    for k,(tag,col) in enumerate((("Azimuthal", AQUA), ("Axial",ORANGE))):
        x=114+173*k
        dot(x,174,5,col)
        t(x+12,174,tag,15,col,True)
    t(635,178,"Summed power / Gaussian reference",15,GREY)
    for j in range(7):
        x=700+51*j
        line((x,209,x,464),GREY if j==1 else FAINT)
        t(x,493,str(j),14,GREY,anchor="mm")
    for i, limit in enumerate((4,8,16)):
        y = 244+91*i
        t(639,y,"1–"+str(limit),16,INK,True)
        for off,key,color in [(-12,"theta",AQUA),(12,"z",ORANGE)]:
            r = get("G",key+str(limit))
            x1, x2 = [700+51*float(r[f]) for f in ("residual","total")]
            line((x1,y+off,x2,y+off),color,2)
            dot(x1,y+off,6,color)
            dot(x2,y+off,6,color)
            dot(x2,y+off,3.5,WHITE)
    for shift, label, filled in [(0,"Observed",False),(143,"Residual",True)]:
        dot(729+shift,525,6,GREY)
        if not filled:
            dot(729+shift,525,3.5,WHITE)
        t(743+shift,525,label,15,GREY)
    t(47,525,"First four harmonics along each axis",15,GREY)
    line((46,557,1054,557))
    t(47,587,"One shell per case at y⁺ = 7.77–9.06. These reductions do not measure time-averaging error.",16,GREY)
    img.save(dest)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
