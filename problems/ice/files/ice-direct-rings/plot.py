"""Compare deterministic single-cycle trials for the six parent geometries."""
from statistics import median
from pathlib import Path
from importlib.util import find_spec
from functools import lru_cache
from PIL import Image, ImageDraw, ImageFont
import csv
import sys

TEXT = "#182E42"
GREY = "#486378"
FAINT = "#DBE5EB"
@lru_cache(None)
def face(px, bold):
    t = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"
    return ImageFont.truetype(str(t/("DejaVuSans"+("-Bold" if bold else "")+".ttf")), px*2)


def render(root, dst):
    im = Image.new("RGB", (2440, 1440), "white")
    d = ImageDraw.Draw(im)
    def at(*p):
        return tuple(round(x*2) for x in p)
    def word(x, y, s, sz=15, color=TEXT, strong=False, loc="lm"):
        d.text(at(x,y),s,font=face(sz,strong),fill=color,anchor=loc)
    def box(x,y,u,v,c):
        d.rectangle(at(x,y,u,v), fill=c)
    def line(x,y,u,v,co,width=1):
        d.line(at(x,y,u,v),fill=co,width=width*2)
    def point(x,y,solid,co,s=4):
        if solid:
            d.ellipse(at(x-s,y-s,x+s,y+s),fill=co)
        else:
            d.rectangle(at(x-s,y-s,x+s,y+s),fill="white",outline=co,width=3)
    ocean="#17629B"
    ochre="#A04C0D"
    with (root/"paired.csv").open(encoding="utf8") as f:
        data=[r for r in csv.DictReader(f) if not r["tag"].startswith("n")]
    assert len(data)==231
    word(38,40,"Energy changes after reversing one directed ring",29,TEXT,True)
    word(38,82,"Rigid TIP4P   /   90, 140 or 160 molecules   /   one proposal per ring   /   change from the published start in kJ/mol",16,GREY)
    line(38,110,1182,110,FAINT)
    for i,(name,col) in enumerate([("Start with an ice core",ocean),("Start without an ice core",ochre)]):
        x=48+i*276
        point(x,147,i==0,col,5)
        word(x+16,147,name,16,col,True)
    word(38,201,"Both relaxations of all 231 rings",19,TEXT,True)
    word(38,234,"Horizontal axis holds oxygen fixed. Vertical axis allows motion.",15,GREY)
    word(650,201,"Direct relaxation of 113 six-membered rings",19,TEXT,True)
    word(650,234,"Each marker is one ring. Dark lines mark group medians.",15,GREY)
    X=lambda r:86+r*8
    Y=lambda r:568-r*10.6
    for v in (0,5,10,15,20,25):
        line(X(0),Y(v),X(60),Y(v),GREY if v==0 else FAINT)
        word(X(0)-12,Y(v),str(v),14,GREY,False,"rm")
    for v in range(0,61,10):
        line(X(v),Y(-3),X(v),Y(27),FAINT)
        word(X(v),620,str(v),14,GREY,False,"mm")
    line(X(0),Y(0),X(27),Y(27),"#8396A6",1)
    word(X(5),Y(19),"Same energy",13,GREY)
    line(X(16),Y(19),X(19),Y(19),GREY)
    for r in sorted(data,key=lambda r:float(r["changed"]),reverse=True):
        inside=r["tag"].endswith("i")
        point(X(float(r["fixed"])),Y(float(r["changed"])),inside,ocean if inside else ochre,3.2)
    word(326,662,"Fixed oxygen  ΔE",16,TEXT,True,"mm")
    small=[r for r in data if r["k"]=="6"]
    lo,hi=-3,24
    assert len(small)==113 and all(lo<float(t["changed"])<hi for t in small)
    U=lambda x:724+(x-lo)/(hi-lo)*427
    for n in [0,5,10,15,20]:
        line(U(n),Y(27),U(n),Y(-3),GREY if not n else FAINT)
        word(U(n),620,str(n),14,GREY,False,"mm")
    for i,name in enumerate(("90i","90d","140i","140d","160i","160d")):
        g=sorted(float(r["changed"]) for r in small if r["tag"]==name)
        y=310+50*i+10*(i//2)
        col=ocean if i%2==0 else ochre
        word(650,y,name[:-1],15,col,True)
        word(701,y,str(len(g)),13,GREY,False,"mm")
        # Stack neighbours in adjacent strips without moving the energy coordinate.
        last=[-100]*7
        for a in g:
            x=U(a)
            j=next(z for z,v in enumerate(last) if x-v>7.2)
            last[j]=x
            point(x,y+((j+1)//2)*(1 if j%2 else -1)*7,i%2==0,col,3)
        x=U(median(g))
        line(x,y-17,x,y+17,TEXT,3)
    word(650,270,"Size",13,GREY)
    word(701,270,"n",13,GREY,False,"mm")
    word(938,662,"Moving oxygen  ΔE",16,TEXT,True,"mm")
    im.save(dst,optimize=True)


if __name__=="__main__":
    render(Path(sys.argv[1]),Path(sys.argv[2]))
