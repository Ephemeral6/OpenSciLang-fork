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

def plot(root,output):
    data=rows(root,"checks")
    scores=rows(root,"scores")
    bands=[r for r in rows(root,"bands") if r["source"]=="trace" and r["derivative"]=="reported"]
    img,text,line,dot,rect=canvas(1090,740)
    text(40,41,"The shear column is consistent after a sign change",26,INK,True)
    text(40,80,"Five pipe cases · outward radial direction · near-wall checks over 5 ≤ y⁺ ≤ 40",17,GREY)
    line((42,106,1045,106))
    for x,name in [(44,"Reτ"),(192,"Signed column"),(426,"Momentum"),(644,"Production"),(853,"Runner-up MAE")]:
        text(x,146,name,15,GREY,True)
    for j,r in enumerate(data):
        y=190+39*j
        vals=[z for z in scores if z["case"]==r["case"] and z["domain"]=="near"]
        text(44,y,r["ReTau"],16,INK,True)
        pos=r["sign"]=="1"
        text(192,y,"+8" if pos else "−8",18,AQUA if pos else ORANGE,True)
        for x,m in [(426,"momentum"),(644,"production")]:
            e=float(next(z["mae"] for z in vals if z["rank"]=="1" and z["method"]==m))
            text(x,y,f"{e:.6f}" if e>1e-8 else "< 10⁻¹⁴",16,INK)
        second=min(float(t["mae"]) for t in vals if t["rank"]=="2")
        text(853,y,f"{second:.5f}",16,INK)
    text(43,396,"Mean absolute errors in wall units. Last column takes the smallest runner-up error across three checks.",14,GREY)
    line((40,429,1048,429))
    text(40,467,"Y5197  /  archive residual minus journal trace  × 10⁻⁶",18,INK,True)
    text(40,501,"Mean difference by distance from the wall. Horizontal axis shows the midpoint of each y/R band.",14,GREY)
    y0=553
    line((45,y0,1046,y0),GREY)
    for i,row in enumerate(bands):
        x=92+100*i
        val=float(row["average"])*1e6
        yy=y0-val*.197
        rect((x-32,min(yy,y0),x+32,max(yy,y0)),AQUA if val>0 else ORANGE)
        text(x,yy+(16 if val<0 else -15),f"{val:+.0f}".replace("-","−"),14,INK,True,"mm")
        text(x,705,f"{.05+.1*i:.2f}",14,GREY,False,"mm")
    img.save(output)


if __name__=="__main__":
    plot(Path(sys.argv[1]),sys.argv[2])
