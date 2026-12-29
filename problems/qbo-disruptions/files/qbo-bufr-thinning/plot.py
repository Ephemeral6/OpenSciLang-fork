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


def render(root,target):
    obs=[r for r in rows(root,"profiles") if r["level"]=="45" and r["main"]=="1"]
    stat=[r for r in rows(root,"matched") if r["level"]=="45"]
    im,txt,line,dot,rect=canvas(956,710)
    txt(33,37,"Sampling choices can reverse the monthly wind",25,INK,True)
    txt(33,73,"Singapore 48698    /    November 2019    /    45 hPa    /    eastward wind in m/s",16,GREY)
    line((33,98,921,98))
    txt(33,125,"Equal weights per day",17,INK,True)
    cols=["full","thin","igra"]
    names=["Full BUFR","Thinned BUFR","IGRA"]
    colors=[AQUA,ORANGE,INK]
    for x,k,c in zip([607,746,877],names,colors):
        txt(x,125,k,14,c,True,"mm")
    def sx(v):
        return 415+126*v
    for v in [-1,0,1]:
        line((sx(v),156,sx(v),317),GREY if v==0 else FAINT)
        txt(sx(v),142,f"{v:+d}" if v else "0",13,GREY,False,"mm")
    for ix,(lab,case,mode) in enumerate([
            ("30 days, strict","main","day"),("16 paired days, strict","main","double"),
            ("30 days, relaxed","local","day"),("19 paired days, relaxed","local","double")]):
        t=next(r for r in stat if r["setting"]==case and r["rule"]==mode)
        y=173+41*ix
        txt(33,y,lab,15,INK,ix<=1)
        vals=[float(t[k]) for k in cols]
        assert max(map(abs,vals))<1.3
        for i,(v,c,cx) in enumerate(zip(vals,colors,[607,746,877])):
            txt(cx,y,f"{v:+.3f}",16,c,True,"mm")
            dot(sx(v),y+(i-1)*9,4,c)
        if ix==1:line((33,y+20,921,y+20))
    line((33,332,921,332))
    txt(33,356,"Strict requires winds at both 30 and 50 hPa in IGRA. Relaxed requires local coverage of 45 hPa.",15,GREY)
    txt(33,383,"Paired days require both 00 and 12 UTC. Positive values indicate westerlies.",15,GREY)
    line((33,409,921,409))
    txt(33,437,"Change from thinning at each of the 46 strict soundings",17,INK,True)
    for x,c,t in [(692,AQUA,"00 UTC"),(818,ORANGE,"12 UTC")]:
        rect((x,429,x+12,441),c)
        txt(x+20,436,t,15,GREY)
    def sy(v):
        return 549-v*14
    for v in (-8,-4,0,4):
        line((76,sy(v),925,sy(v)),GREY if v==0 else FAINT)
        txt(62,sy(v),str(v),14,GREY,False,"rm")
    for r in obs:
        v=float(r["thin_full"])
        assert -8<v<6
        day=int(r["day"])
        h=int(r["hour"])//12
        x=89+(day-1)*28+h*11
        rect((x-4,min(sy(v),549),x+4,max(sy(v),549)),[AQUA,ORANGE][h])
        if abs(v)>4:
            txt(x,sy(v)+(12 if v<0 else -15),f"{v:+.2f}",14,INK,True,"mm")
    for i in [1,5,10,15,20,25,30]:
        txt(94+(i-1)*28,686,str(i),14,GREY,False,"mm")
    im.save(target)


if __name__=="__main__":
    render(Path(sys.argv[1]),sys.argv[2])
