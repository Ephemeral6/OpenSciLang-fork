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


def draw(root):
    fig,txt,line,dot,box=canvas(1096,567)
    txt(31,37,"About half the gap can be removed within IDs",25,INK,True)
    txt(31,74,"French colour names   /   66 neighbouring pairs   /   47 IDs that repeated both colours",16,GREY)
    txt(31,122,"A   Three ways to pair the answers",18,INK,True)
    txt(594,122,"B   Share removable within IDs",18,INK,True)
    data={r["mode"]:r for r in rows(root,"conditions")}
    primary=data["primary"]
    axis=lambda x:55+8.64*x
    for i,(label,k) in enumerate([("Independent draws within IDs","R"),
                                    ("Best pairing within IDs","F"),
                                    ("Best pairing after pooling","D")]):
        y=185+93*i
        txt(55,y,label,16,INK)
        x=axis(100*float(primary[k]))
        txt(527,y,f"{float(primary[k]):.2%}",16,INK,True,"rm")
        hi=axis(100*float(primary["F"]))
        lo=axis(100*float(primary["D"]))
        box((55,y+18,lo,y+38),"#A4B6C6")
        if i<2:
            box((lo,y+18,hi,y+38),ORANGE)
        if not i:
            box((hi,y+18,x,y+38),AQUA)
    for k in range(0,51,10):
        txt(axis(k),435,str(k)+"%",14,GREY,anchor="mm")
    for j,(name,col) in enumerate([("Within IDs",AQUA),("Across IDs",ORANGE)]):
        x=55+225*j
        box((x,470,x+12,482),col)
        txt(x+24,476,name,14)
    x=lambda r:775+308*r
    line((x(.5),175,x(.5),487),INK)
    txt(x(.5),157,"50%",14,INK,True,"mm")
    for j,(k,title) in enumerate([("k5","5 neighbours"),("primary","10 neighbours"),
                                 ("k20","20 neighbours"),("k40","40 neighbours"),
                                 ("mutual","Mutual 10"),("id_weight","Equal ID weights"),
                                 ("exact2","Exactly two"),("all","All pairs")]):
        y=189+j*40
        r=float(data[k]["fraction"])
        txt(594,y,title,14,INK,k=="primary")
        line((775,y,x(.8),y),FAINT)
        dot(x(r),y,5,AQUA if k=="primary" else GREY)
        txt(1069,y,f"{r:.1%}",14,AQUA if k=="primary" else INK,k=="primary","rm")
    box((0,514,1096,567),BG)
    txt(31,539,"Each pairing preserves the observed name proportions. The main percentage is the ratio of two mean gaps.",15,GREY)
    return fig


if __name__=="__main__":
    draw(Path(sys.argv[1])).save(sys.argv[2])
