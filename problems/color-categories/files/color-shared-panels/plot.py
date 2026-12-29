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
    data={t["group"]:t for t in rows(root,"summary") if t["case"]=="primary"}
    im,text,line,dot,rect=canvas(956,663)
    text(34,38,"Sharing test speakers raises joint success more",26,INK,True)
    text(34,75,"World Color Survey    /    Each task trains on five speakers and tests on five others",16,GREY)
    line((34,102,922,102))
    text(34,130,"Change from independent draws  (percentage points)",17,INK,True)
    modes=[("train","Train",ORANGE),("test","Test",AQUA),("cov","Both",INK)]
    centers=[710,795,880]
    for x,(k,label,c) in zip(centers,modes):
        rect((x-20,149,x+20,155),c)
        text(x,173,label,15,c,True,"mm")
    def scale(x):
        return 205+111*x
    for tick in range(5):
        x=scale(tick)
        line((x,184,x,447))
        text(x,168,str(tick),14,GREY,False,"mm")
    for ix,(key,label) in enumerate([("AF","Africa"),("AP","Asia / Oceania"),
                                    ("NC","N. / C. America"),("SA","South America"),("all","All languages")]):
        t=data[key]
        y=211+52*ix
        if key=="all":
            rect((24,y-24,933,y+24),BG)
        text(35,y,label,16,INK,key=="all")
        for x,d,(k,lab,c) in zip(centers,[-12,0,12],modes):
            v=100*float(t[k])
            assert 0<v<4
            rect((scale(0),y+d-4,scale(v),y+d+4),c)
            text(x,y,f"{v:.3f}",16,c,True,"mm")
    line((34,469,922,469))
    text(34,501,f'Partition of the full {100*float(data["all"]["cov"]):.3f} points by orthogonal projection',19,INK,True)
    t=data["all"]
    pos=34
    for k,col in [("singleton",AQUA),("higher","#47759A"),("residual",ORANGE)]:
        val=float(t[k])/float(t["cov"])
        rect((pos,531,pos+888*val,554),col)
        pos+=888*val
    for k,x,label,c in [("singleton",34,"Individual terms",AQUA),
                         ("higher",370,"Higher-order panel terms","#365D7A"),
                         ("residual",786,"Residual",ORANGE)]:
        text(x,585,f'{float(t[k])*100:.3f}   {label}',16,c,True)
    text(34,628,"Train and test comparisons overlap. The three components below the divider add up before rounding.",15,GREY)
    im.save(dest)


if __name__=="__main__":
    render(Path(sys.argv[1]),sys.argv[2])
