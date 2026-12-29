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

def chart(root,file):
    img,text,line,dot,rect=canvas(1090,708)
    data=rows(root,"example")
    text(38,38,"An analytic perturbation can vanish on every sampled ring",25,INK,True)
    text(38,77,"Y998   /   axial fluctuations   /   the added cross-sectional mean square stays at 10⁻⁶",17,GREY)
    line((38,103,1055,103))
    text(38,138,"Added axial variance near the same unsampled point",18,INK,True)
    text(38,168,"Each panel zooms in tenfold and rescales its vertical axis. Only the first panel spans the full gap.",15,GREY)
    for j,n in enumerate((1,10,100)):
        a=[(float(r["x"]),float(r["variance"])) for r in data if int(r["factor"])==n]
        x0=65+348*j
        center=a[len(a)//2][1]
        x=lambda s: x0+141*(1+n*s)
        y=lambda v: 422-162*v/center
        text(x(0),218,f"Centre  {center:.6f}",18,AQUA,True,"mm")
        line((x0,422,x0+282,422),GREY)
        line((x0,y(center),x0+282,y(center)),FAINT)
        for (u,v),(s,t) in zip(a,a[1:]):
            line((x(u),y(v),x(s),y(t)),AQUA,2)
        dot(x(0),y(center),4,AQUA)
        if j==0:
            for side in (-1,1):
                dot(x(side),422,6,ORANGE)
        for k in (-1,0,1):
            text(x(k/n),445,f"{k/n:g}".replace("-","−"),14,GREY,False,"mm")
        text(x(0),478,"L = "+str(5082*n),15,INK,True,"mm")
    text(545,522,"Position in squared radius relative to the half-gap   /   the two sampled rings are at −1 and +1",15,GREY,False,"mm")
    rect((38,557,1052,665),BG)
    text(62,585,"What the samples can miss",17,INK,True)
    text(62,617,"At L = 508200 the added variance exceeds 0.2541 by an analytic bound. Quadrature gives 0.405486.",15,INK)
    text(62,643,"The construction imposes no dissipation budget and is not a time-evolving simulation.",15,GREY)
    img.save(file)


if __name__=="__main__":
    chart(Path(sys.argv[1]),sys.argv[2])
