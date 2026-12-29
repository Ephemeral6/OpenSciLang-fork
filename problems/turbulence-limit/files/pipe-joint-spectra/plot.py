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


def panel(root):
    fig, text, line, dot, rect = canvas(1080,568)
    text(34,35,"A common two-dimensional spectrum exists at both limits",24,INK,True)
    text(34,71,"Five pipe flows   /   205 radial locations   /   Separate matrices at each radius",16,GREY)
    text(34,117,"A    Sufficient test, worst endpoint",19,INK,True)
    text(548,117,"B    Peak relative to the profile grid peak",19,INK,True)
    x=lambda v: 105+(v-0.84)*911
    z=lambda v: 582+(v+0.08)*4520
    for i in range(5):
        u=.9+.1*i
        if u>1.22:
            continue
        X=x(u)
        line((X,157,X,424),INK if i==1 else FAINT)
        text(X,443,f"{u:.1f}",14,GREY,anchor="mm")
    text(x(1),148,"threshold",13,GREY,anchor="mm")
    for i in range(6):
        u=-.08+i*.02
        X=z(u)
        line((X,157,X,424),GREY if i==4 else FAINT)
        text(X,443,"0" if i==4 else f"{u:+.2f}",14,GREY,anchor="mm")
    peaks = {r["case"]:r for r in rows(root,"peaks") if r["factor"]=="upper_hi_exact"}
    for i,s in enumerate(rows(root,"series")):
        y=186+53*i
        text(42,y,s["ReTau"],16,INK,True)
        a,b = (float(s[k]) for k in ("initial_min","final_min"))
        line((x(a),y,x(b),y),FAINT,3)
        dot(x(a),y,6,ORANGE)
        dot(x(a),y,3,WHITE)
        dot(x(b),y,6,AQUA)
        text(x(b)+12,y,f"{b:.3f}",13,AQUA,True)
        item=peaks[s["case"]]
        p=float(item["grid_profile"])
        for dy,label,col in [(-7,"grid",GREY),(7,"quad",AQUA)]:
            l=z(float(item[label+"_min"])-p)
            h=z(float(item[label+"_max"])-p)
            line((l,y+dy,h,y+dy),col,3)
            for at in [l,h]:
                line((at,y+dy-4,at,y+dy+4),col,2)
        text(540,y,s["ReTau"],14,INK,True)
    text(42,149,"Reτ",13,GREY)
    text(540,149,"Reτ",13,GREY)
    dot(48,478,6,ORANGE)
    dot(48,478,3,WHITE)
    text(62,478,"Direct test",15)
    dot(223,478,6,AQUA)
    text(236,478,"After rank-one decomposition",15)
    line((550,478,580,478),GREY,3)
    text(590,478,"Grid",15)
    line((725,478,755,478),AQUA,3)
    text(765,478,"Three-point interpolation",15)
    rect((0,514,1080,568),BG)
    text(34,540,"Below 1, the direct test is inconclusive. The ranges reflect zero-mode choices. Sampling error is outside this model.",15,GREY)
    return fig


if __name__ == "__main__":
    panel(Path(sys.argv[1])).save(sys.argv[2])
