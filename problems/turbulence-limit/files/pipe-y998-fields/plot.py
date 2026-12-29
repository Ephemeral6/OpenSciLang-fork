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
    fig, txt, line, dot, rect = canvas(1050, 550)
    txt(30, 37, "Pipe flow at the grid peak of the released variance profile", 24, INK, True)
    txt(30, 72, "One cylinder per snapshot   /   Fixed radius in each case   /   Velocity in wall units", 16, GREY)
    txt(30, 115, "A   Axial variance", 19, INK, True)
    txt(555, 115, "B   Maximum compatible weight at Y998", 18, INK, True)
    vals = rows(root,"moments")
    xt = lambda x: 108+370*(x-6.4)/2
    for x in [6.4, 6.8, 7.2, 7.6, 8.0, 8.4]:
        line((xt(x),151,xt(x),401))
        txt(xt(x),418,f"{x:.1f}",14,GREY,anchor="mm")
    for j,case in enumerate(rows(root,"conditions")):
        y = 191+j*84
        txt(44,y-9,case["ReTau"],17,INK,True)
        txt(44,y+13,"n="+case["frames"],13,GREY)
        sub={r["group"]:float(r["zz"]) for r in vals if r["Reb"]==case["Reb"]}
        xs=[x for k,x in sub.items() if k.endswith(".h5")]
        assert min(xs)>=6.4 and max(xs)<=8.4
        line((xt(min(xs)),y-1,xt(max(xs)),y-1),FAINT,2)
        for i, v in enumerate(xs):
            dot(xt(v),y-1+(i%3-1)*8,3.5,GREY)
        a,b=xt(sub["profile"]),xt(sub["pooled"])
        line((a,y-22,a,y+22),ORANGE,2)
        dot(b,y+23,5,AQUA)
    dot(55,466,4,GREY)
    txt(66,466,"Snapshot",14)
    line((199,456,199,476),ORANGE,2)
    txt(211,466,"Profile",14)
    dot(318,466,5,AQUA)
    txt(331,466,"Pooled snapshots",14)
    best=max(float(v["lower"]) for v in rows(root,"bounds")
             if v["mean"]=="1" and v["multiplier"]=="1.0")
    def fixed(recipe):
        return max(float(v["lower"]) for v in rows(root,"equal_weights")
                   if v["recipe"]==recipe and v["Reb"]=="37700")
    labels=[("Swap columns 7 and 9, equal weights",fixed("swap"),ORANGE),
            ("Swap columns 7 and 9, free weights",best,ORANGE),
            ("Set column 7 to zero, equal weights",fixed("drop"),AQUA)]
    for j,(title,f,color) in enumerate(labels):
        y = 175+j*84
        txt(575,y,title,15,INK,False)
        txt(997,y,f"{100*f:.2f}%",16,color,True,"rm")
        rect((575,y+19,997,y+32),BG)
        rect((575,y+19,575+422*f,y+32),color)
    txt(575,414,"Maximum weight of the three snapshots",15,INK,True)
    txt(575,441,"The remainder may have any mean and covariance.",14,GREY)
    txt(575,465,"The unedited table is infeasible at every weight.",14,GREY)
    line((30,500,1020,500))
    txt(30,524,"The weights describe compatible mixtures. The actual time window is unknown.",15,GREY)
    return fig


if __name__=="__main__":
    draw(Path(sys.argv[1])).save(sys.argv[2])
