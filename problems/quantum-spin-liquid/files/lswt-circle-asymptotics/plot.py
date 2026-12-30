"""Display the non-monotone error of finite boundary corrections."""
from math import log10
from pathlib import Path
from importlib.util import find_spec
from functools import lru_cache
from PIL import Image, ImageDraw, ImageFont
import csv
import sys

TEXT = "#182E42"
GREY = "#486378"
FAINT = "#DBE5EB"
@lru_cache(None)
def face(px, bold):
    t = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"
    return ImageFont.truetype(str(t/("DejaVuSans"+("-Bold" if bold else "")+".ttf")), px*2)


def render(root, dst):
    im = Image.new("RGB", (2400, 1410), "white")
    d = ImageDraw.Draw(im)
    def at(*p):
        return tuple(round(x*2) for x in p)
    def word(x, y, s, sz=15, color=TEXT, strong=False, loc="lm"):
        d.text(at(x,y),s,font=face(sz,strong),fill=color,anchor=loc)
    def box(x,y,u,v,c):
        d.rectangle(at(x,y,u,v), fill=c)
    def line(x,y,u,v,co,width=1):
        d.line(at(x,y,u,v),fill=co,width=width*2)
    def dot(x,y,co,shape):
        if shape==0:
            d.ellipse(at(x-5,y-5,x+5,y+5),fill=co)
        if shape==1:
            box(x-5,y-5,x+5,y+5,co)
        if shape==2:
            d.polygon([at(x-6,y+5),at(x+6,y+5),at(x,y-6)],fill=co)
    def val(t):
        return abs(float(t.strip("[]").split()[0]))
    with (root/"corrected.csv").open(encoding="utf8") as f:
        data=list(csv.DictReader(f))
    word(38,40,"How many endpoint terms help a fixed partial sum?",29,TEXT,True)
    word(38,82,"Absolute error at z = 1/2 on a log scale. Each curve uses both endpoints and a fixed highest Taylor order N.",17,GREY)
    line(38,111,1162,111,FAINT)
    cols=["#A54613","#3359A7","#007369"]
    top=202
    bottom=575
    def Y(log):
        return top+(bottom-top)*(-log-1)/16
    for ix,(label,title) in enumerate([("F","Loss multiplied by π²"),("G","Single-log combination")]):
        left=96+ix*584
        right=left+405
        def X(k):
            return left+(right-left)*k/13
        word(left-59,153,label+"    "+title,19,TEXT,True)
        for power in (2,5,8,11,14,17):
            line(left,Y(-power),right,Y(-power),FAINT)
            word(left-14,Y(-power),"1e−"+str(power),14,GREY,False,"rm")
        for k in [0,1,2,3,5,9,13]:
            word(X(k),bottom+26,str(k),14,GREY,False,"mm")
        for shape,n in enumerate([16,32,64]):
            table=[r for r in data if r["label"]==label and int(r["n"])==n]
            assert [int(r["last"])+1 for r in table]==[1,2,3,5,9,13]
            pts=[(0,val(table[0]["uncorrected"]))]+[(int(r["last"])+1,val(r["both"])) for r in table]
            points=[(X(k),Y(log10(a))) for k,a in pts]
            co=cols[shape]
            for a,b in zip(points,points[1:]):
                line(*a,*b,co,2)
            for x,y in points:
                dot(x,y,co,shape)
            word(right+15,points[-1][1],f"N = {n}",15,co,True)
    word(598,646,"Number of singular terms retained per endpoint     ·     0 is the uncorrected Taylor sum",17,TEXT,False,"mm")
    im.save(dst,optimize=True)


if __name__=="__main__":
    render(Path(sys.argv[1]),Path(sys.argv[2]))
