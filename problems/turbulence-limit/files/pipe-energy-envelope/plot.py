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

def plot(root,output):
    img,text,line,dot,rect=canvas(1100,760)
    data=rows(root,"costs")
    compare=rows(root,"summary")
    text(43,42,"Measured profiles and spectra constrain the gradient budget",24,INK,True)
    text(43,78,"Five pipe cases   /   conditional on stationary energy balance and the stated spectral convention",16,GREY)
    line((43,106,1057,106))
    text(43,145,"Minimum share used",18,INK,True)
    for x,c,s in [(353,AQUA,"Mean flow"),(547,"#4779A0","Nonzero modes"),(798,FAINT,"Remaining at most")]:
        rect((x,137,x+15,152),c)
        text(x+24,145,s,14,INK)
    for j,r in enumerate(data):
        y=198+43*j
        total=float(r["Reb"])
        text(47,y,"Reτ "+r["ReTau"],15,INK,True)
        x=165
        for k,c in (("mean",AQUA),("rigorous_fluctuation","#4779A0"),("remainder",FAINT)):
            v=float(r[k])/total
            w=872*v
            rect((x,y-14,x+w,y+14),c)
            text(x+w/2,y,f"{v:.1%}",14,INK if c==FAINT else WHITE,True,"mm")
            x+=w
    line((43,412,1057,412))
    text(43,452,"Upper bounds on continuous axial variance",18,INK,True)
    for x,c,s in [(548,AQUA,"Full lower cost"),(807,ORANGE,"No reserved cost")]:
        dot(x,452,5,c)
        text(x+14,452,s,14,INK)
    scale=lambda v:170+31*v
    for v in range(0,26,5):
        line((scale(v),491,scale(v),689))
        text(scale(v),715,str(v),14,GREY,False,"mm")
    for j,(r,t) in enumerate(zip(data,compare)):
        y=509+41*j
        text(47,y,"Reτ "+r["ReTau"],15,INK,True)
        a,b=float(t["full"]),float(t["none"])
        line((scale(a),y,scale(b),y),FAINT,4)
        dot(scale(a),y,6,AQUA)
        dot(scale(b),y,6,ORANGE)
        text(scale(a)-14,y,f"{a:.2f}",14,AQUA,True,"rm")
        text(scale(b)+14,y,f"{b:.2f}",14,ORANGE,True)
    img.save(output)


if __name__=="__main__":
    plot(Path(sys.argv[1]),sys.argv[2])
