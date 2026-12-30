"""Separate observed coefficient errors from certified cumulative bounds."""
from math import log10,log2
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
    im = Image.new("RGB", (2400, 1400), "white")
    d = ImageDraw.Draw(im)
    def at(*p):
        return tuple(round(x*2) for x in p)
    def word(x, y, s, sz=15, color=TEXT, strong=False, loc="lm"):
        d.text(at(x,y),s,font=face(sz,strong),fill=color,anchor=loc)
    def box(x,y,u,v,c):
        d.rectangle(at(x,y,u,v), fill=c)
    def line(x,y,u,v,co,width=1):
        d.line(at(x,y,u,v),fill=co,width=width*2)
    def point(x,y,i,co):
        if i==5:
            d.polygon([at(x-6,y+4),at(x+6,y+4),at(x,y-6)],fill=co)
        elif i==4:
            box(x-4,y-4,x+4,y+4,co)
        else:
            d.ellipse(at(x-4,y-4,x+4,y+4),fill=co)
    def table(name,lag):
        with (root/(name+".csv")).open(encoding="utf8") as f:
            return [r for r in csv.DictReader(f) if int(r["lag"])==lag]
    colors={5:"#9E4320",4:"#30548F",3:"#00725F"}
    word(38,41,"Relative errors in the scaled spin-wave coefficients",28,TEXT,True)
    word(38,83,"Binary64 arithmetic   /   same input coefficients   /   logarithmic error scales",17,GREY)
    line(38,110,1162,110,FAINT)
    for i,(lag,label) in enumerate([(5,"Original, five lags"),(4,"Four lags"),(3,"Three lags")]):
        x=46+235*i
        line(x,146,x+30,146,colors[lag],2)
        point(x+15,146,lag,colors[lag])
        word(x+40,146,label,16,colors[lag],True)
    top=260
    bottom=590
    for side in (0,1):
        left=104+side*586
        right=left+432
        if not side:
            head="Observed against exact fractions"
            sub="Worst column at each sampled order, n = 8 to 64"
            ymin,ymax=-17,17
            ticks=[-16,-8,0,8,16]
            xx=lambda n:left+(n-8)/56*(right-left)
            marks=[8,16,32,48,64]
        else:
            head="Upper bounds from exact residuals"
            sub="Worst case through order n for the two new formulas"
            ymin,ymax=-15,-8.75
            ticks=[-15,-13,-11,-9]
            xx=lambda n:left+(log2(n)-6)/11*(right-left)
            marks=[64,256,1024,4096,16384,131072]
        yy=lambda a:bottom-(a-ymin)/(ymax-ymin)*(bottom-top)
        word(left-66,197,head,18,TEXT,True)
        word(left-66,231,sub,15,GREY)
        for y in ticks:
            line(left,yy(y),right,yy(y),FAINT)
            word(left-12,yy(y),"1" if not y else "1e"+str(y).replace("-","−"),14,GREY,False,"rm")
        for n in marks:
            word(xx(n),bottom+24,str(n),13,GREY,False,"mm")
        for lag in ([4,3] if side else [5,4,3]):
            pts=[]
            for r in table("certified" if side else "comparison",lag):
                n=int(r["n"])
                if not side and (n<8 or n>64):
                    continue
                v=float(r["all_relative_upper"]) if side else max(float(r["relative_"+c]) for c in "ABCD")
                assert ymin<log10(v)<ymax
                pts.append((xx(n),yy(log10(v))))
            for a,b in zip(pts,pts[1:]):
                line(*a,*b,colors[lag],2)
            for q in pts:
                point(*q,lag,colors[lag])
        word((left+right)/2,bottom+60,"Order n"+("   (log scale)" if side else ""),15,TEXT,True,"mm")
    im.save(dst,optimize=True)


if __name__=="__main__":
    render(Path(sys.argv[1]),Path(sys.argv[2]))
