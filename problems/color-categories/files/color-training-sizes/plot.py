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


def run(root,target):
    data=rows(root,"by_size")
    cols=["both","only_edge","only_ring","neither"]
    colors=[AQUA,"#99BADD","#EFC77A",ORANGE]
    im,text,line,dot,rect=canvas(920,572)
    text(34,36,"How many languages gain on both tasks?",26,INK,True)
    text(34,73,"WCS    /    79 languages    /    2 held-out speakers    /    first hue block starts at column 1",16,GREY)
    line((34,99,886,99))
    text(34,131,"Train",15,GREY,True)
    centers=[551,644,747,848]
    for x,h,c in zip(centers,["Both","Edge only","Ring only","Neither"],colors):
        rect((x-19,111,x+19,116),c)
        text(x,133,h,15,INK,True,"mm")
    for i,d in enumerate(data):
        y=169+39*i
        if d["m"]=="5":
            rect((23,y-19,895,y+19),BG)
        text(55,y,d["m"],17,INK,True,"mm")
        left=99
        counts=[int(d[k]) for k in cols]
        assert sum(counts)==79
        for n,c,x in zip(counts,colors,centers):
            if n:
                rect((left,y-11,left+5*n-1,y+11),c)
            left+=5*n
            text(x,y,str(n),17,INK if c not in (AQUA,ORANGE) else c,True,"mm")
    line((34,438,886,438))
    text(34,470,"Across every feasible size for each language",19,INK,True)
    t=next(d for d in rows(root,"summary") if d["case"]=="primary" and d["rule"]=="all_sizes")
    for x,c,k,h in zip((34,246,460,674),(AQUA,INK,ORANGE,GREY),
                        ("both","only_edge","neither","varies"),
                        ("always both","edge only","always neither","signs vary")):
        text(x,521,t[k],27,c,True)
        text(x+50,522,h,16,GREY)
    assert t["only_ring"]=="0"
    im.save(target)


if __name__=="__main__":
    run(Path(sys.argv[1]),sys.argv[2])
