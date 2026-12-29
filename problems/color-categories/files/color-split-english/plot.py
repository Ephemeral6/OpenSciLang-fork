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
    img,text,line,dot,rect=canvas(1040,666)
    main=rows(root,"main")[0]
    text(40,39,"Separating English samples trims the worst pairing",26,INK,True)
    text(40,78,"Mean absolute error for Himba naming distances across 1,137 neighbouring colour pairs",17,GREY)
    line((40,103,1000,103))
    text(40,136,"One donor pair per chart",17,INK,True)
    text(998,136,"Lower error is better",15,GREY,False,"rm")
    x=lambda v: 330+(v-.21)*8350
    for j in range(21,29):
        pos=x(j/100)
        line((pos,171,pos,353))
        text(pos,366,f"{j/100:.2f}",14,GREY,False,"mm")
    pairs=rows(root,"pairs")
    for name,values,y,col,key in [("Together",pairs[:2],211,ORANGE,"grouped"),
                                  ("Separate",pairs[2:],308,AQUA,"split")]:
        mean=float(main[key])
        text(40,y-10,name,18,col,True)
        text(40,y+15,f"Mean {mean:.5f}",15,GREY)
        coords=sorted((x(float(z["mae"])),z["pair"]) for z in values)
        line((coords[0][0],y,coords[-1][0],y),col,2)
        for ix,(xx,pair) in enumerate(coords):
            dot(xx,y,6,col)
            text(xx,y+(-23 if ix%2==0 else 23),pair,15,col,True,"mm")
        a=x(mean)
        rect((a-4,y-11,a+4,y+11),INK)
    text(40,400,"A  US English      B  British English      C  French      D  Greek               Vertical mark = mean over pairs",15,GREY)
    line((40,427,1000,427))
    text(40,460,"Where can the mean error change?",18,INK,True)
    text(1000,460,"Himba value vs. the six forecasts",15,GREY,False,"rm")
    n=int(main["edges"])
    left=40
    for key,col,label in [("tie",FAINT,"Same"),("better",AQUA,"Better"),("worse",ORANGE,"Worse")]:
        count=int(main[key])
        right=left+960*count/n
        rect((left,486,right,524),col)
        text((left+right)/2,505,f"{count}",16,INK if key=="tie" else WHITE,True,"mm")
        left=right
    text(40,552,"Unchanged outside the range",16,INK,True)
    text(40,581,f'{main["lower"]} below all predictions and {main["higher"]} above all predictions.',15,GREY)
    text(625,552,"Inside the range",16,INK,True)
    text(625,581,f'{main["better"]} improve and {main["worse"]} worsen when split.',15,GREY)
    rect((0,611,1040,666),BG)
    text(40,638,"Equal sample inclusion in both rules. Each colour contributes ten distinct IDs per draw.",15,INK)
    img.save(target)


if __name__=="__main__":
    plot(Path(sys.argv[1]),sys.argv[2])
