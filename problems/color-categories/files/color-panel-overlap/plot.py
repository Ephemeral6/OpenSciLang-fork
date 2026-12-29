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


def render(root,dest):
    data=[r for r in rows(root,"statistics") if r["case"]=="primary" and
          r["area"]=="all" and r["minimum"]=="15"]
    assert len(data)==6 and all(int(t["languages"])==70 for t in data)
    im,txt,line,dot,rect=canvas(946,686)
    txt(34,37,"Joint success by number of shared speakers",26,INK,True)
    txt(34,73,"70 WCS languages with at least 15 complete speakers     /     5 train and 5 test per task",16,GREY)
    line((34,99,912,99))
    txt(34,121,"One panel shared, overlap varied in the other",19,INK,True)
    dot(551,120,5,AQUA)
    txt(567,121,"Test shared",15,AQUA,True)
    rect((722,115,732,125),ORANGE)
    txt(745,121,"Training shared",15,ORANGE,True)
    def y(val):
        return 387-50*(val-55)
    def x(i):
        return 115+148*i
    for t in range(55,60):
        line((98,y(t),890,y(t)))
        txt(79,y(t),str(t)+"%",14,GREY,False,"rm")
    for i in range(6):
        txt(x(i),411,str(i),15,INK,True,"mm")
    for k,c,offset in [("train",ORANGE,21),("test",AQUA,-20)]:
        vals=[100*float(r["cross_rate_fix_"+k]) for r in data]
        for i,v in enumerate(vals):
            assert 55<v<60
            if i:line((x(i-1),y(vals[i-1]),x(i),y(v)),c,2)
        for i,v in enumerate(vals):
            if i==5 and k=="train":
                continue
            if k=="test":dot(x(i),y(v),5,c if i<5 else INK)
            else:rect((x(i)-5,y(v)-5,x(i)+5,y(v)+5),c)
            txt(x(i),y(v)+offset,f"{v:.2f}%",14,c if i<5 else INK,True,"mm")
    txt(476,436,"People in common between the two nonfixed panels",15,GREY,False,"mm")
    line((34,464,912,464))
    txt(34,493,"A joint win is lost after replacing one speaker",19,INK,True)
    txt(34,522,"Percentage of all replacements, weighted equally by language",15,GREY)
    for y0,k,lab,c in [(565,"train","Test speaker",ORANGE),(610,"test","Training speaker",AQUA)]:
        p=100*float(data[4]["loss_fix_"+k])
        txt(35,y0,lab,16,INK,True)
        rect((214,y0-11,214+77*p,y0+11),c)
        txt(228+77*p,y0,f"{p:.2f}%",16,c,True)
    txt(34,654,"The lower panel compares both tasks before and after the swap. The reverse changes are equally common.",14,GREY)
    im.save(dest)


if __name__=="__main__":
    render(Path(sys.argv[1]),sys.argv[2])
