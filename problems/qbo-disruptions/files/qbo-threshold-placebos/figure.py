"""Plot the survival of exact fits under a closed common error radius."""
from collections import Counter
from pathlib import Path
from importlib.util import find_spec
from functools import lru_cache
from PIL import Image, ImageDraw, ImageFont
import csv
import sys

TEXT = "#182E42"
GREY = "#486378"
FAINT = "#DBE5EB"
def data(root, key):
    with (root/(key+".csv")).open(encoding="utf8") as f:
        return [v for v in csv.DictReader(f) if v["pool"] == "eligible"]


@lru_cache(None)
def face(px, bold):
    t = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"
    return ImageFont.truetype(str(t/("DejaVuSans"+("-Bold" if bold else "")+".ttf")), px*2)


def render(root, dst):
    im = Image.new("RGB", (2440, 1410), "white")
    d = ImageDraw.Draw(im)
    def at(*p):
        return tuple(round(x*2) for x in p)
    def word(x, y, s, sz=15, color=TEXT, strong=False, loc="lm"):
        d.text(at(x,y),s,font=face(sz,strong),fill=color,anchor=loc)
    def box(x,y,u,v,c):
        d.rectangle(at(x,y,u,v), fill=c)
    def line(x,y,u,v,c,w=1):
        d.line(at(x,y,u,v),fill=c,width=2*w)
    rows=data(root,"endpoints")
    special=[r for r in data(root,"special") if r["four_year"]=="1"]
    word(38,39,"How much wind error can a perfect fit tolerate?",29,TEXT,True)
    word(38,82,"136 December pairs   /   204 scorable months   /   strict majority of stations   /   fresh thresholds for each pair",17,GREY)
    line(38,110,1182,110,FAINT)
    word(38,149,"Pairs still separated at each radius",20,TEXT,True)
    word(38,183,"Each step loses one or more pairs. The endpoint counts as failure.",15,GREY)
    left=81
    right=611
    top=270
    bottom=585
    X=lambda z:left+z*(right-left)/.75
    Y=lambda n:bottom-(bottom-top)*n/80
    for n in (0,20,40,60,80):
        line(left,Y(n),right,Y(n),FAINT)
        word(left-15,Y(n),str(n),15,GREY,False,"rm")
    for i in range(6):
        x=X(i*.15)
        word(x,bottom+24,f"{i*.15:.2f}",15,GREY,False,"mm")
    word((left+right)/2,bottom+61,"Closed radius per coordinate (m/s)",16,TEXT,False,"mm")
    for k,c,name,tx in [("0","#00675F","Any",485),("3","#3655A1","3 sets",329),
                        ("2","#A34C0B","2 sets",173),("1","#6A547B","1 set",38)]:
        freq=Counter(int(r["gap"]) for r in rows if r["boxes"]==k and int(r["gap"]))
        n=sum(freq.values())
        line(tx,226,tx+23,226,c,4)
        word(tx+33,226,f"{name} ({n})",15,c,True)
        a=left
        for step,count in sorted(freq.items()):
            u=X(step/60000000000)
            line(a,Y(n),u,Y(n),c,3)
            line(u,Y(n),u,Y(n-count),c,3)
            n-=count
            a=u
        assert n==0
    line(650,138,650,642,FAINT)
    word(682,149,"Decembers four years apart",20,TEXT,True)
    word(682,183,"Largest open radius in m/s. No pair fits with one set.",15,GREY)
    word(682,227,"Years",15,GREY,True)
    centers=(907,1019,1131)
    for x,label in zip(centers,("2 sets","3 sets","Any")):
        word(x,227,label,15,GREY,True,"mm")
    for i,r in enumerate(special):
        y=269+42*i
        yr=r["one"][:4]+" + "+r["two"][:4]
        ref=r["one"]=="201512"
        word(682,y,("★ " if ref else "")+yr,16,"#844600" if ref else TEXT,ref)
        for x,field in zip(centers,("g2","g3","unlimited")):
            z=int(r[field])/60000000000
            palette=["#EFF3F6","#D3E8E5","#99D1C7","#55AF9F","#00675F"]
            grade=0 if not z else 1+(z>.12)+(z>.25)+(z>.45)
            box(x-53,y-18,x+53,y+18,palette[grade])
            word(x,y,f"{z:.3f}" if z else "—",16,"white" if grade==4 else TEXT,ref,"mm")
    word(682,611,"★  Historical targets      —  No fit even at zero error",15,GREY)
    word(682,646,"Any = no limit on the number of threshold sets.",15,GREY)
    im.save(dst,optimize=True)


if __name__=="__main__":
    render(Path(sys.argv[1]),Path(sys.argv[2]))
