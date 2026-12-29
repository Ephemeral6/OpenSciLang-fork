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
    with (root/(name+".csv")).open(encoding="utf8") as f:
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


def draw(root,dst):
    label={v["station"]:v for v in rows(root,"sites")}
    pairs=[r for r in rows(root,"matched") if r["month"]=="202001" and r["sample"]=="primary"
           and r["qualified"]=="1" and r["hPa"]=="45"]
    spans={r["station"]:r for r in rows(root,"pressure") if r["month"]=="202001" and r["rule"]=="omit"}
    assert len(spans)==len(pairs)==24 and all(v["count"]=="1" for v in spans.values())
    ordered=sorted(pairs,key=lambda r:float(r["km"]))
    a=max(float(r["low"]) for r in spans.values())
    b=min(float(r["high"]) for r in spans.values())
    x=lambda p:408+30*(p-35)
    u=lambda y:942+33*(y+7)
    img,text,line,dot,rect=canvas(1240,1115)
    text(42,42,"Where do matched wind profiles agree with Singapore?",31,INK,True)
    text(42,85,"January 2020   /   Station pairs share hours within each day   /   Sorted by distance from Singapore",18,GREY)
    line([40,117,1200,117],FAINT,2)
    text(42,154,"Station",18,INK,True)
    text(357,154,"Days",17,INK,True,"rm")
    text(408,154,"Shared negative interval (hPa)",18,INK,True)
    text(928,154,"Other site at 45 hPa (m/s)",17,INK,True)
    for i in range(24):
        j=230+33*i
        if i%2==0:
            rect([35,j-16,1212,j+16],BG)
    rect([x(a),214,x(b),1005],"#D6EFEB")
    for p in (35,38,40,42,45,48,50):
        line([x(p),214,x(p),1005],FAINT)
        text(x(p),192,str(p),15,GREY,p==45,"mm")
    for v in (-6,-4,-2,0,1):
        line([u(v),214,u(v),1005],INK if v==0 else FAINT)
        text(u(v),192,str(v),15,GREY,v==0,"mm")
    for i,r in enumerate(ordered):
        y=230+33*i
        key=r["station"]
        loc=label[key]["label"].split("/")[0].strip().replace(" INTERNATIONAL AIR","").title()
        lo,hi=[float(spans[key][k]) for k in ["low","high"]]
        m,top=float(r["site_day"]),float(r["site_max_delete"])
        color=AQUA if hi>45 else ORANGE
        text(43,y,key[-5:],14,GREY)
        text(111,y,loc,15,INK if color==AQUA else color,color==ORANGE)
        text(350,y,r["days"],15,GREY,False,"rm")
        rect([x(lo),y-4,x(hi),y+4],color)
        line([u(m),y,u(top),y],GREY,2)
        dot(u(m),y,5,INK)
        rect([u(top)-4,y-4,u(top)+4,y+4],color)
    for i in range(214,1005,6):
        line([x(45),i,x(45),i+3],INK,1)
    text(44,1041,f"All 24 intervals overlap from {a:.2f} to {b:.2f} hPa.",18,AQUA,True)
    dot(666,1041,5,INK)
    text(682,1041,"All matched days",16,INK)
    rect([854,1037,862,1045],AQUA)
    text(873,1041,"Largest mean after a 5-day gap",16,INK)
    text(44,1081,"A bar requires negative means at both stations before and after each five-calendar-day omission.",16,GREY)
    img.save(dst,optimize=True)


if __name__=="__main__":
    draw(Path(sys.argv[1]),Path(sys.argv[2]))
