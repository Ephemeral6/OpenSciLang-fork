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
    img,text,line,dot,rect=canvas(1080,757)
    stats=[r for r in rows(root,"strategy") if r["domain"]=="all"]
    opt=rows(root,"frontier")
    data=[("Language weights",[r for r in stats if r["rule"]=="languages"]),
          ("Precision weights",[r for r in stats if r["rule"]=="precision"]),
          ("Best at fewest losses",opt),
          ("Best mean",[r for r in stats if r["rule"]=="mean"])]
    text(40,43,"Better mean error comes at a cost to some languages",26,INK,True)
    text(40,82,"World Color Survey   /   79 languages   /   reweighting three external regions per target region",16,GREY)
    line((40,109,1040,109))
    text(42,150,"Rule",16,INK,True)
    text(274,150,"MSE reduction  × 10⁻⁶",16,AQUA,True)
    text(694,150,"Languages worse off",16,ORANGE,True)
    for i,(label,b) in enumerate(data):
        value=sum(int(r["n"])*float(r["gain"]) for r in b)/79*1e6
        count=sum(int(r.get("worse",r.get("minimum"))) for r in b)
        y=211+68*i
        if i==2:
            rect((20,310,1060,446),BG)
        text(42,y,label,16,INK,True)
        rect((274,y-9,274+value*51,y+9),AQUA)
        text(287+value*51,y,f"{value:.3f}",15,INK,True)
        rect((694,y-9,694+count*10,y+9),ORANGE)
        text(707+count*10,y,str(count),15,INK,True)
    text(42,476,"Shaded rows use target outcomes to compute limits. The first two rules use donors alone.",15,GREY)
    line((40,507,1040,507))
    text(42,542,"Minimum number worse off when each target region must improve",18,INK,True)
    labels=("Africa","Asia & Oceania","N. & Central America","South America")
    for i,(label,t) in enumerate(zip(labels,opt)):
        x=42+i*259
        text(x,586,label,15,INK,True)
        n=int(t["n"])
        k=int(t["minimum"])
        for j in range(n):
            xx=x+17*(j%13)
            yy=621+21*(j//13)
            rect((xx,yy,xx+11,yy+13),ORANGE if j<k else "#C2D3DD")
        text(x,690,f"{k} of {n}",18,ORANGE,True)
    text(42,730,"The comparison starts from equal region weights. Any strict increase in loss counts, however small.",14,GREY)
    img.save(target)


if __name__=="__main__":
    plot(Path(sys.argv[1]),sys.argv[2])
