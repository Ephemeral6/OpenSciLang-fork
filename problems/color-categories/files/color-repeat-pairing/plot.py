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


def figure(folder):
    im,txt,line,dot,rect=canvas(1070,571)
    txt(34,36,"Same colour, same responses, different pairings",26,INK,True)
    txt(34,72,"Disagreement in recorded names, averaging colour samples equally within each group",16,GREY)
    txt(35,122,"A    Probability of different names",19,INK,True)
    txt(724,122,"B    Difference by colour",19,INK,True)
    x=lambda v:227+472*v
    for j in range(5):
        t=x(j*.2)
        line((t,174,t,430))
        txt(t,157,str(j*20)+"%",14,GREY,anchor="mm")
    for i,r in enumerate(rows(folder,"primary")):
        y=205+i*65
        txt(35,y-9,r["sample"],16,INK,True)
        txt(35,y+12,r["chips"]+" colours",13,GREY)
        u,v=x(float(r["within"])),x(float(r["between"]))
        line((u,y,v,y),"#9BADBB",2)
        dot(u,y,6,AQUA)
        dot(v,y,6,ORANGE)
        dot(v,y,3,WHITE)
        txt(u-11,y,f"{float(r['within']):.1%}",14,AQUA,True,"rm")
        txt(v+11,y,f"{float(r['between']):.1%}",14,ORANGE,True)
        sides=[int(r[k]) for k in ("positive","zero","negative")]
        t=723.
        for val,col,ink in zip(sides,[AQUA,FAINT,ORANGE],[WHITE,INK,WHITE]):
            end=t+310*val/sum(sides)
            rect((t,y-16,end,y+16),col)
            txt((t+end)/2,y,str(val),13,ink,True,"mm")
            t=end
    txt(724,157,"Number of colours",14,GREY)
    for i,(label,color) in enumerate((("Same ID",AQUA),("Different IDs",ORANGE))):
        z=245+178*i
        dot(z,471,6,color)
        if i:
            dot(z,471,3,WHITE)
        txt(z+15,471,label,15)
    for z,label,color in [(725,"Lower",AQUA),(836,"Tie",FAINT),(921,"Higher",ORANGE)]:
        rect((z,465,z+12,477),color)
        txt(z+18,471,label,14,INK)
    rect((0,513,1070,571),BG)
    txt(35,540,"Lower and higher compare same-ID disagreement with different-ID disagreement at the same colour.",15,GREY)
    return im


if __name__=="__main__":
    figure(Path(sys.argv[1])).save(sys.argv[2])
