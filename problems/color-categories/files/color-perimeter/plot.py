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
    img,text,line,dot,rect=canvas(1080,755)
    values=rows(root,"bands")
    middle=[r for r in rows(root,"interior") if r["region"]=="all"]
    text(40,42,"The strongest transfer comes from the lightest rows",26,INK,True)
    text(40,80,"World Color Survey   /   79 languages   /   240 overlapping three-by-three windows",16,GREY)
    line((40,104,1040,104))
    text(42,140,"Eight-edge contrast",18,INK,True)
    text(392,140,"MSE reduction by test rows  × 10⁻⁶",18,INK,True)
    grid=[(85,209),(182,209),(279,209),(279,291),(279,373),(182,373),(85,373),(85,291)]
    for i,(x,y) in enumerate(grid):
        xx,yy=grid[(i+1)%8]
        col=AQUA if i%2 else ORANGE
        line((x,y,xx,yy),col,4)
        tx=(x+xx)/2
        ty=(y+yy)/2
        text(tx+(-21 if tx==85 else 21 if tx==279 else 0),
             ty+(-19 if ty==209 else 19 if ty==373 else 0),
             "+" if i%2 else "−",24,col,True,"mm")
    for x,y in grid:
        dot(x,y,8,INK)
    dot(182,291,6,FAINT)
    text(182,321,"unused",13,GREY,False,"mm")
    text(182,434,"Alternate signs, then divide by 8",14,GREY,False,"mm")
    for j,r in enumerate(values):
        y=193+43*j
        val=1e6*float(r["gain"])
        text(396,y,r["first"]+"–"+r["last"],17,INK,True)
        rect((455,y-9,455+2.5*val,y+9),AQUA if j==0 else "#507996")
        text(465+2.5*val,y,f"+{val:.2f}",15,INK,j==0)
    line((455,170,455,426),GREY)
    line((40,465,1040,465))
    text(40,501,"Keep the same 160 middle test windows. Change the training rows.",18,INK,True)
    text(40,537,"Mean squared error reduction  × 10⁻⁶    /    Five training and five test speakers",15,GREY)
    labels={"00":"Middle only","01":"Middle + darkest","10":"Middle + lightest","11":"All rows"}
    opts={r["include_B"]+r["include_I"]:r for r in middle}
    for i,k in enumerate(("00","01","10","11")):
        v=1.e6*float(opts[k]["gain"])
        y=583+i*39
        text(42,y,labels[k],15,INK,i==0)
        stop=302+v*53
        line((302,y,stop,y),AQUA if v>0 else ORANGE,3)
        dot(stop,y,6,AQUA if v>0 else ORANGE)
        text(stop+(-15 if v<0 else 15),y,f"{v:+.2f}".replace("-","−"),16,INK,True,
             "rm" if v<0 else "lm")
    line((302,565,302,722),GREY)
    img.save(target)


if __name__=="__main__":
    plot(Path(sys.argv[1]),sys.argv[2])
