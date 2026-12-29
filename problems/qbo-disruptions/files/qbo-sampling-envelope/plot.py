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
    img,text,line,dot,rect=canvas(1160,938)
    x=lambda p:280+36*(p-30)
    labels={"201911":"Nov 2019","201912":"Dec 2019","202001":"Jan 2020"}
    colors={"201911":"#7A5A97","201912":ORANGE,"202001":AQUA}
    text(46,43,"When does the monthly wind stay westward?",32,INK,True)
    text(46,87,"Singapore 48698    /    Three matched data treatments    /    Negative eastward wind component",18,GREY)
    line([46,119,1114,119],FAINT,2)
    text(46,157,"A",19,AQUA,True)
    text(80,157,"Pressure intervals negative under every included rule",21,INK,True)
    text(1100,158,"hPa",16,GREY,True,"rm")
    records=rows(root,"bands")
    records={(r["month"],r["group"]):r for r in records if r["source"]=="joint"}
    groups=["day","base5","full"]
    names=["Day mean","5 rules","All rules"]
    for p in (30,35,40,45,50):
        line([x(p),216,x(p),512],FAINT)
        text(x(p),199,str(p),16,GREY,p==45,"mm")
    for i,m in enumerate(labels):
        h=227+104*i
        text(45,h+28,labels[m],18,colors[m],True)
        for j,k in enumerate(groups):
            y=h+29*j
            r=records[m,k]
            text(250,y,names[j],15,INK,j==2,"rm")
            if r["low"]:
                a,b=map(float,(r["low"],r["high"]))
                rect([x(a),y-7,x(b),y+7],colors[m])
                text(1127,y,f"{a:.2f}–{b:.2f}",15,INK,j==2,"rm")
            else:
                text(296,y,"No shared interval",15,GREY)
        if i<2:
            line([42,h+81,1127,h+81],FAINT)
    for v in range(214,507,7):
        line([x(45),v,x(45),v+4],INK,2)
    text(46,542,"Common profiles across 30–50 hPa. The full set adds all five-day gaps to the day and paired-day means.",15,GREY)
    line([46,565,1114,565],FAINT,2)
    text(46,602,"B",19,AQUA,True)
    text(80,602,"Largest attainable mean at 45 hPa, allowing any within-day weights",20,INK,True)
    text(46,639,"m/s",15,GREY,True)
    data=rows(root,"adversarial")
    xx=lambda k:128+54*k
    yy=lambda v:778-21*v
    for v in range(-4,7,2):
        line([xx(0),yy(v),xx(15),yy(v)],INK if v==0 else FAINT,2 if v==0 else 1)
        text(100,yy(v),f"{v:+d}" if v else "0",15,INK,False,"rm")
    for k in range(16):
        text(xx(k),884,str(k),15,GREY,False,"mm")
    for i,m in enumerate(labels):
        d={}
        for r in data:
            if r["month"]!=m or r["level"]!="45":
                continue
            k=int(r["drop"])
            d[k]=max(d.get(k,-100),float(r["maximum"]))
        points=[(xx(k),yy(d[k])) for k in sorted(d)]
        line([c for p in points for c in p],colors[m],3)
        for u,v in points:
            dot(u,v,4,colors[m])
        u,v=points[-1]
        text(u+15,v,labels[m]+f"   {d[max(d)]:+.2f}",15,colors[m],True)
    text(532,917,"Number of valid days omitted, up to half of the sample",16,GREY,anchor="mm")
    img.save(dst,optimize=True)


if __name__=="__main__":
    draw(Path(sys.argv[1]),Path(sys.argv[2]))
