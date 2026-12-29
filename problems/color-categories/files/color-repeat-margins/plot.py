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


def figure(root):
    im,txt,line,dot,rect=canvas(1100,574)
    txt(35,37,"How much can pairing change under fixed name counts?",24,INK,True)
    txt(35,72,"French sample   /   403 colours   /   1,312 pairs retained for scoring",16,GREY)
    txt(34,121,"A    Smallest possible gap",19,INK,True)
    txt(747,121,"B    Eight possible tables",19,INK,True)
    data={v["mode"]:v for v in rows(root,"bounds") if v["sample"]=="French"}
    dist=rows(root,"distribution")
    obs=100*float(data["primary"]["observed_gain"])
    half=obs/2
    limits={}
    for k in ["primary","two","triple","multi"]:
        limits[k]=100*min(float(v["contrast"]) for v in dist if v["sample"]=="French" and v["mode"]==k)
    for k in ["one","all"]:
        r=next(v for v in rows(root,"optimization") if v["mode"]==k and v["sign"]=="1")
        limits[k]=float(r["witness"])*100
    x=lambda p: 227+18.8*p
    for p in (0,5,10,15,20):
        X=x(p)
        line((X,161,X,429))
        txt(X,450,str(p),14,GREY,anchor="mm")
    line((x(half),157,x(half),430),GREY)
    txt(x(half),148,"Half",13,GREY,True,"mm")
    labels=["Scored cells only","Also other pairs","Also 3+ responses","All repeats","Also singletons","All responses"]
    for i,(k,v) in enumerate(limits.items()):
        y=183+46*i
        txt(35,y,labels[i],15,INK,i==5)
        rect((x(0),y-8,x(obs),y+8),FAINT)
        rect((x(0),y-8,x(v),y+8),AQUA)
        line((x(half),y-8,x(half),y+8),WHITE,1)
        txt(x(obs)+10,y,f"{v:.3f}",15,INK,True)
    txt(420,482,"Between-ID minus within-ID disagreement (percentage points)",14,GREY,anchor="mm")
    subset=[r for r in dist if r["sample"]=="French" and r["mode"]=="primary"]
    txt(750,148,"Scored cells only",14,GREY)
    for j,v in enumerate(subset):
        y=185+34*j
        a=int(v["relative_slot_count"])
        val=100*float(v["contrast"])
        ink=ORANGE if abs(val-obs)<1e-6 else AQUA
        txt(750,y,f"{val:.3f}",14,ink,True)
        rect((821,y-8,821+a/512*168,y+8),ink)
        txt(830+a/512*168,y,f"{100*a/sum(int(b['relative_slot_count']) for b in subset):.1f}%",13,ink,True)
    txt(750,460,"Share of assignments to slots",14,GREY)
    txt(750,485,"Observed table in orange",14,ORANGE)
    rect((0,520,1100,574),BG)
    txt(34,547,"Every case preserves the scored colour counts. Extra cells can offset changes in each ID’s total use of a name.",15,GREY)
    return im


if __name__=="__main__":
    figure(Path(sys.argv[1])).save(sys.argv[2])
