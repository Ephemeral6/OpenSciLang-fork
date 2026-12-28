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
    img,t,line,dot,rect = canvas(1130,630)
    t(43,42,"What improves a prediction of near-wall variance?",28,bold=True)
    t(44,88,"Six nested filters, four axial harmonics. The wall-scale model uses archived means and spectra.",18,GREY)
    bycase=[r for r in rows(out,"by_case") if r["method"]=="primary"]
    t(44,148,"A    Error relative to zero prediction",18,bold=True)
    t(645,148,"B    Slopes across filters in case G",18,bold=True)
    series=[("height","No wavelength shift",GREY),("full","Full scaling",AQUA),
            ("amp_only","Amplitude only",ORANGE)]
    for i,(k,l,col) in enumerate(series):
        x=[52,341,551][i]
        line((x,194,x+30,194),col,3)
        t(x+41,194,l,15,col,True)
    dot(827,194,5,INK)
    t(840,194,"Fit to G at each cutoff",15,INK,True)
    for i in range(5):
        x=105+i*94
        line((x,230,x,505))
        t(x,526,f"{i*.2:.1f}",14,GREY,anchor="mm")
    for j,r in enumerate(bycase):
        y=249+46*j
        t(52,y,r["case"],17,INK,True)
        for off,(key,lab,col) in zip((-9,0,9),series):
            x=105+float(r[key])*470
            line((105,y+off,x,y+off),col,2)
            dot(x,y+off,4,col)
        t(550,y,f"{float(r['full']):.3f}",14,AQUA,True,anchor="rm")
    data=[r for r in rows(out,"by_scale") if r["case"]=="G"]
    for j in range(5):
        y=504-66*j
        line((676,y,1077,y))
        t(661,y,f"{j*.4:.1f}",13,GREY,anchor="rm")
    for k,lab,col in series:
        a=[(677+80*j,504-165*float(r["b_"+k])) for j,r in enumerate(data)]
        line(np.array(a).ravel(),col,3)
    for j,r in enumerate(data):
        x=677+80*j
        dot(x,504-165*float(r["b_oracle"]),5,INK)
        t(x,526,str(int(float(r["length"]))),14,GREY,anchor="mm")
    t(45,561,"Smaller is better. Teal numbers give full-model errors.",15,GREY)
    t(660,561,"Half-weight wavelength in wall units",15,GREY)
    line((45,585,1086,585))
    t(44,607,"The filled dots in B use the test data. None of the three prediction curves uses slopes fitted to those dots.",14,GREY)
    img.save(dest)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
