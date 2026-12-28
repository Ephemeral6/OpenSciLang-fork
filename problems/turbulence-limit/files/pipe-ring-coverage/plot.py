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

def main(out,dest):
    import numpy as np
    img,t,line,dot,rect=canvas(1150,692)
    t(46,43,"Is one cross-section typical of the whole shell?",30,bold=True)
    t(47,87,"Normalized prediction error for the first four azimuthal harmonics of short-wave energy. Lower is better.",17,GREY)
    t(47,149,"A   Error distribution over all rings",19,bold=True)
    t(631,149,"B   Average first, then score",19,bold=True)
    rect((46,495,554,553),BG)
    scores=[x for x in rows(out,"scores") if int(x["K"])==4]
    for j in range(5):
        x = 107+104*j
        line((x,220,x,553))
        t(x,577,f"{j/4:.2f}",13,GREY,anchor="mm")
    line((56,186,94,186),GREY,2)
    t(103,186,"10–90%",14,GREY)
    dot(228,186,5,AQUA)
    t(240,186,"Median",14,GREY)
    dot(373,186,5,ORANGE)
    t(388,186,"First ring",14,GREY)
    for i,r in enumerate(scores):
        y=245+i*56
        t(64,y,r["case"],17,INK,True)
        x0,x1,x2,first=[107+416*float(r[k]) for k in ("p10","median","p90","first")]
        line((x0,y,x2,y),GREY,2)
        for x in (x0,x2):
            line((x,y-5,x,y+5),GREY,1)
        dot(x1,y,6,AQUA)
        dot(first,y,5,ORANGE)
        if i==5:
            t(first, y-18, "0.076",13,ORANGE,True,anchor="mm")
            t(x1+4, y-18, "0.228",13,AQUA,True,anchor="mm")
    t(632,186,"Periodic axial windows, upper cutoffs held fixed",14,GREY)
    def Y(x):
        return 215-112*np.log10(x)
    for val in (1,.3,.1,.03,.01,.003,.001):
        y=Y(val)
        line((705,y,1063,y))
        t(690,y,str(val),13,GREY,anchor="rm")
    for case,color in zip("BCDEFG",(INK,"#6961A2","#3478A3","#9F6218","#6E8251",AQUA)):
        r=[z for z in rows(out,"windows") if z["case"]==case and z["K"]=="4"]
        pts=[(706+44*j,Y(float(z["full"]))) for j,z in enumerate(r)]
        line(np.array(pts).ravel(),color,3 if case=="G" else 2)
        for x,y in pts:
            dot(x,y,3,color)
        t(x+13,y+(-4 if case=="C" else 4 if case=="E" else 0),case,14,color,True)
    for j,lab in ((0,"Ring"),(2,"1/64"),(4,"1/16"),(6,"1/4"),(8,"Full")):
        t(706+44*j,577,lab,13,GREY,anchor="mm")
    t(106,609,"Error at a single position",15,GREY)
    t(690,609,"Fraction of one pipe period",15,GREY)
    line((45,635,1105,635))
    t(45,664,"The right panel uses a log error axis and categorical window widths. The final point retains only the axial mean.",15,GREY)
    img.save(dest)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
