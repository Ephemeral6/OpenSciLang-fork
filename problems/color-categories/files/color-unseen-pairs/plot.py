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

def plot(root,target):
    img,text,line,dot,rect=canvas(1080,694)
    a=rows(root,"angles")
    r=rows(root,"rotation")[0]
    x=lambda t:100+20.4*t
    y=lambda s:249-2.75*s
    text(44,42,"Can other languages predict unseen Himba colour pairs?",26,INK,True)
    text(44,81,"Change in mean squared error when adding cross-colour naming information",17,GREY)
    line((44,104,1036,104))
    text(44,132,"MSE reduction  × 10⁻⁶",16,INK,True)
    text(1030,132,"Positive values favour the extra predictor",15,AQUA,True,"rm")
    for t in (-60,-40,-20,0,20):
        line((100,y(t),1018,y(t)),GREY if t==0 else FAINT)
        text(85,y(t),str(t).replace("-","−"),14,GREY,False,"rm")
    for j in range(7):
        pos=x(7.5*j)
        line((pos,157,pos,446),FAINT)
        text(pos,463,f"{7.5*j:g}°",14,GREY,False,"mm")
    prev=None
    for row in a:
        lo,hi=x(float(row["start_deg"])),x(float(row["stop_deg"]))
        s=float(row["gain"])*1.e6
        c=AQUA if s>0 else ORANGE
        if prev is not None:
            line((lo,prev,lo,y(s)),c,2)
        line((lo,y(s),hi,y(s)),c,2)
        prev=y(s)
    g=float(a[0]["gain"])*1e6
    shift=next(z for z in a if float(z["start_deg"])<=22.5<float(z["stop_deg"]))
    g2=float(shift["gain"])*1e6
    dot(x(0),y(g),6,ORANGE)
    text(119,y(g)+15,f"Original  {g:.2f}".replace("-","−"),15,ORANGE,True)
    dot(x(22.5),y(g2),6,AQUA)
    text(x(22.5)+10,y(g2)-36,f"Half-sector shift  +{g2:.2f}",15,AQUA,True)
    text(558,495,"Origin of the eight 45° hue sectors",16,INK,True,"mm")
    rect((44,523,1036,622),BG)
    text(68,547,"Share of angular range",15,INK,True)
    text(68,586,f'{100*float(r["share_better"]):.2f}% better',21,AQUA,True)
    text(330,586,f'{100*float(r["share_worse"]):.2f}% worse',21,ORANGE,True)
    text(661,547,"Uniform angle average",15,INK,True)
    val=f'{1.e6*float(r["mean"]):.2f}'.replace("-","−")
    text(661,586,val+" × 10⁻⁶",21,INK,True)
    text(44,656,"1,137 edges · 30 complete IDs · all 15 + 15 splits · training and test colours disjoint within each fold",15,GREY)
    img.save(target)


if __name__=="__main__":
    plot(Path(sys.argv[1]),sys.argv[2])
