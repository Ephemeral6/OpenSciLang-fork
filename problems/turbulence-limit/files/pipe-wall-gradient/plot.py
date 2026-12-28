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

def main(root,dest):
    import numpy as np
    img,t,line,dot,rect=canvas(1160,687)
    t(42,42,"Where does the wall gradient predict the velocity?",29,bold=True)
    t(44,86,"One cross-section of pipe case G. Fixed slopes use the mean velocity and, in the full model, its gradient.",17,GREY)
    t(44,142,"A    First four azimuthal harmonics",19,bold=True)
    for j,(text,col) in enumerate((("Velocity",INK),("Full model",AQUA),("Amplitude alone",ORANGE))):
        x=44+159*j
        line((x,180,x+24,180),col,3)
        t(x+32,180,text,14,col,True)
    t(662,142,"B    Cumulative squared error ratio",18,bold=True)
    t(663,179,"Smaller values indicate a closer match.",15,GREY)
    table=rows(root,"bands")
    m=rows(root,"modes")
    theta=np.linspace(0,2*np.pi,601)
    for i,ring in enumerate(("17","21")):
        y=290+183*i
        data=[r for r in table if r["ring"]==ring and r["start"]=="1"]
        few=[r for r in m if r["ring"]==ring and int(r["k"])<=4]
        ref=data[0]
        basis=np.exp(1j*np.outer(theta,np.arange(1,5)))
        u,z=[np.array([complex(float(r[name+"_re"]),float(r[name+"_im"])) for r in few])
             for name in ("velocity","shear")]
        t(46,y-72,"y⁺ = %.2f"%float(ref["height"]),14,INK,True)
        for val in (-2,0,2):
            t(73,y-22*val,str(val),12,GREY,anchor="rm")
            line((82,y-22*val,591,y-22*val),GREY if val==0 else FAINT)
        for h,col in [(u,INK),(z*float(ref["U"])/2,ORANGE),(z*float(ref["predict"]),AQUA)]:
            f=2*(basis@h).real
            assert max(abs(f)) < 3.2
            line(np.column_stack([np.linspace(82,591,len(f)),y-22*f]).ravel(),col,2)
        for val in (0,.1,.2,.3):
            off=y+67-val*449
            line((708,off,1108,off))
            t(698,off,f"{val:.1f}",13,GREY,anchor="rm")
        for key,col in [("score_full",AQUA),("score_amp",ORANGE)]:
            pts=[(708+80*j,y+67-449*float(row[key])) for j,row in enumerate(data)]
            line(np.array(pts).ravel(),col,2)
            for x,h in pts:
                dot(x,h,4,col)
    for j in range(5):
        t(82+509*j/4,570,str(90*j)+"°",14,GREY,anchor="mm")
    for j,row in enumerate(data):
        t(708+80*j,570,row["end"],14,GREY,anchor="mm")
    t(78,600,"Angle around the pipe",15,GREY)
    t(703,600,"Highest included harmonic",15,GREY)
    line((44,628,1114,628))
    t(45,652,"Each ring is centered. The four harmonics in A contain 9.33% and 10.52% of total ring variance, respectively.",16,GREY)
    img.save(dest)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
