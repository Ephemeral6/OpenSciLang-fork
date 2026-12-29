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


def chart(folder):
    import math
    fig, txt, line, dot, rect = canvas(1030, 568)
    txt(32,34,"How rapidly do the spin-wave corrections converge?",24,INK,True)
    txt(32,69,"Square lattice at zero temperature   /   ε = |g − 1/2|   /   Magnetization loss per spin",15,GREY)
    purple = "#7254A2"
    for n,(side,name) in enumerate([("N","Néel,  g < 1/2"), ("C","Collinear,  g > 1/2")]):
        off=497*n
        txt(32+off,113,("A    " if n==0 else "B    ")+name,19,INK,True)
        def X(v):
            return off+79+392*(v-2)/18
        def Y(v):
            return 155+v*4.65
        for j in range(0,61,10):
            line((X(2),Y(j),X(20),Y(j)))
            txt(66+off,Y(j),"1" if j==0 else f"10⁻{str(j).translate(str.maketrans('0123456789','⁰¹²³⁴⁵⁶⁷⁸⁹'))}",14,GREY,anchor="rm")
        for k in [2,5,10,15,20]:
            txt(X(k),453,str(k),15,GREY,anchor="mm")
        txt(X(11),483,"Exponent k in ε = 10⁻ᵏ",15,GREY,anchor="mm")
        data=[v for v in rows(folder,"near") if v["side"]==side]
        for field,col in [("residual",ORANGE),("after_first",purple),("after_all",AQUA)]:
            points=[]
            for v in data:
                y=-math.log10(abs(float(v[field].split()[0].strip("["))))
                points.append((X(int(v["label"])),Y(y)))
            line(tuple(a for pair in points for a in pair),col,2)
            for x,y in points:
                if field=="after_first":
                    rect((x-3,y-3,x+3,y+3),col)
                else:
                    dot(x,y,3.5,col)
                    if field=="residual":
                        dot(x,y,1.9,WHITE)
    rect((0,510,1030,568),BG)
    txt(29,538,"Absolute error",15,INK,True)
    for x,t,c in [(224,"Prior formula",ORANGE),(468,"First correction",purple),(725,"All terms shown",AQUA)]:
        line((x-13,538,x+13,538),c,2)
        if c==purple:
            rect((x-3,535,x+3,541),c)
        else:
            dot(x,538,4,c)
            if c==ORANGE:
                dot(x,538,2,BG)
        txt(x+22,538,t,15,INK)
    return fig


if __name__=="__main__":
    chart(Path(sys.argv[1])).save(sys.argv[2])
