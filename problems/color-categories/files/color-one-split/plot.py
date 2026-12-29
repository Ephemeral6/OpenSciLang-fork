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
    data=sorted(rows(root,"census"),key=lambda t:float(t["p_both"]))
    im,text,line,dot,rect=canvas(920,590)
    text(34,37,"Both predictions improve on the same split",26,INK,True)
    text(34,75,"World Color Survey    /    5 training speakers and 5 other speakers for testing",16,GREY)
    line((34,101,886,101))
    text(34,132,"79 languages ordered by joint success rate",17,INK,True)
    dot(518,132,5,AQUA)
    text(532,132,"Both means improve",14,GREY)
    rect((713,127,723,137),ORANGE)
    text(735,132,"Other mean signs",14,GREY)
    def y(p):
        return 408-228*p
    for p in [0,.25,.50,.75,1]:
        line((91,y(p),880,y(p)),GREY if p==.5 else FAINT)
        text(76,y(p),f"{p:.0%}",14,GREY,False,"rm")
    for i,r in enumerate(data):
        x=97+i*9.95
        z=y(float(r["p_both"]))
        if r["mean_signs"]=="++":
            dot(x,z,3.8,AQUA)
        else:
            rect((x-3.7,z-3.7,x+3.7,z+3.7),ORANGE)
        if i in (0,19,39,59,78):
            text(x,428,str(i+1),14,GREY,False,"mm")
    line((34,455,886,455))
    text(34,483,"Averages and frequencies can disagree",18,INK,True)
    for j,name in enumerate(["Walpiri","Yupik","Guahibo","Kuku-Yalanji"]):
        t=next(x for x in data if x["language"]==name)
        x=34+j*220
        fill=AQUA if t["mean_signs"]=="++" else ORANGE
        text(x,519,name,16,INK,True)
        text(x,550,format(float(t["p_both"]),".3%"),19,fill,True)
        text(x+99,550,"mean "+t["mean_signs"].replace("-","−"),14,GREY)
    im.save(target)


if __name__=="__main__":
    run(Path(sys.argv[1]),sys.argv[2])
