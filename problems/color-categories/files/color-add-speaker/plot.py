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


def draw(root,dst):
    table=[r for r in rows(root,"averages") if r["t"]=="5" and r["group"]=="fixed" and r["cutoff"]=="10"]
    changes=rows(root,"declines")
    people=[r for r in rows(root,"language") if r["t"]=="5" and int(r["both_down"])]
    people.sort(key=lambda r:(-int(r["both_down"]),r["language"]))
    down={(r["id"],int(r["m1"])) for r in changes if r["t"]=="5"}
    assert len(down)==86 and len(people)==12
    img,text,line,dot,rect=canvas(1120,945)
    text(44,43,"Adding one training speaker can undo a joint win",30,INK,True)
    text(44,86,"World Color Survey    /    Test group fixed at five    /    Both held-out prediction errors must fall",18,GREY)
    line([44,117,1075,117],FAINT,2)
    text(44,151,"A",20,AQUA,True)
    text(79,151,"Averages over 79 languages",20,INK,True)
    for x,s in [(52,"Training size"),(237,"Joint win rate"),(532,"Lost"),(700,"New"),(972,"Net change")]:
        text(x,195,s,16,GREY)
    for i,r in enumerate(table):
        y=234+40*i
        n=int(r["m"])
        p=float(r["both"])
        text(63,y,str(n) if n==2 else f"{n-1} → {n}",18,INK,True)
        rect([220,y-8,220+230*p,y+8],AQUA)
        text(393,y,f"{100*p:.2f}%",17,INK,True)
        if i:
            lost,gained=float(r["lost"]),float(r["new"])
            rect([631-1380*lost,y-8,631,y+8],ORANGE)
            rect([632,y-8,632+1380*gained,y+8],AQUA)
            text(620-1380*lost,y,f"{100*lost:.2f}%",16,ORANGE,False,"rm")
            text(644+1380*gained,y,f"{100*gained:.2f}%",16,AQUA)
            text(978,y,f"+{100*(gained-lost):.2f} pp",17,INK,True)
    line([631,253,631,374],INK)
    text(47,394,"Lost and new are percentages of all moves. Their difference is the rate change in percentage points.",16,GREY)
    line([44,425,1075,425],FAINT,2)
    text(44,462,"B",20,AQUA,True)
    text(79,462,"12 languages had at least one decline across all feasible sizes",20,INK,True)
    text(48,505,"Language",15,GREY)
    text(610,505,"Size after adding a speaker",15,GREY,anchor="mm")
    text(1055,505,"Declines",15,GREY,anchor="rm")
    start,step=236,39
    for k in range(3,21):
        text(start+(k-3)*step,542,str(k),15,GREY,anchor="mm")
    for i,r in enumerate(people):
        y=573+25*i
        text(49,y,r["language"],16,INK)
        n=int(r["n"])
        for k in range(3,21):
            u=start+(k-3)*step
            if k>n-5:
                text(u,y,"·",18,GREY,anchor="mm")
            else:
                rect([u-16,y-9,u+16,y+9],ORANGE if (r["id"],k) in down else "#DCEAEF")
        text(1037,y,r["both_down"],16,INK,True,"rm")
    for u,c,s in [(50,ORANGE,"Lower rate"),(240,"#DCEAEF","Equal or higher")]:
        rect([u,894,u+26,909],c)
        text(u+40,902,s,16,INK)
    text(480,902,"·   Unavailable",16,INK)
    text(1060,902,"86 declines in 1,044 steps",16,INK,True,"rm")
    img.save(dst,optimize=True)


if __name__=="__main__":
    draw(Path(sys.argv[1]),Path(sys.argv[2]))
