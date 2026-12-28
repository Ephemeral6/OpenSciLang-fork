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
    image,t,line,dot,rect = canvas(1150,705)
    t(42,40,"What creates the broad pattern in squared velocity?",29,bold=True)
    t(43,83,"First four azimuthal harmonics on a near-wall shell. Axial averaging separates two contributions.",18,GREY)
    t(43,136,"A   Reconstructed fluctuations",19,bold=True)
    for x,lab,col in [(48,"Axial variance",AQUA),(239,"Squared axial mean",ORANGE),(473,"Sum",INK)]:
        line((x,174,x+19,174),col,3)
        t(x+28,174,lab,15,col)
    shifts = rows(root, "shifts")
    samples = np.arange(501)*2*np.pi/500
    with np.load(root/"primary.npz",allow_pickle=False) as data:
        for idx,c in enumerate(("F","G")):
            g = data[c+"_theta"]
            base = np.exp(1j*np.outer(samples,np.arange(1,5)))
            a = 2*(base @ g[0]).real
            b = 2*(base @ g[1:].sum(axis=0)).real
            y = 297+211*idx
            t(48,y-78,c,19,INK,True)
            for lev in (-1,0,1):
                line((99,y-lev*74,585,y-lev*74), FAINT if lev else GREY)
                t(90,y-lev*74,str(lev),13,GREY,anchor="rm")
            for j in range(5):
                x=99+486*j/4
                if idx==1:
                    t(x,y+99,str(90*j)+"°",14,GREY,anchor="mm")
            for arr,col,width in [(a,ORANGE,2),(b,AQUA,3),(a+b,INK,2)]:
                assert max(abs(arr)) < 1.25
                pts = np.column_stack((np.linspace(99,585,len(arr)),y-74*arr))
                line(pts.ravel(),col,width)
    t(654,136,"B   Power / mean after shifting bands",18,bold=True)
    t(655,174,"Variance alone",15,AQUA,True)
    t(854,174,"With squared mean",15,INK,True)
    rect((644,523,1119,578),BG)
    for m in range(7):
        x = 711+62*m
        line((x,202,x,580),GREY if m == 1 else FAINT)
        t(x,607,str(m),14,GREY,anchor="mm")
    for i,c in enumerate("BCDEFG"):
        y=228+64*i
        t(663,y,c,17,INK,True)
        for off,k,col in ((-9,0,AQUA),(9,1,INK)):
            r=next(z for z in shifts if z["case"]==c and z["axis"]=="theta" and
                   z["kind"]=="dyadic" and int(z["include_zero"])==k)
            v=float(r["ratio"])
            xx=711+62*v
            line((711,y+off,xx,y+off),col,2)
            dot(xx,y+off,4,col)
            t(xx+11,y+off,f"{v:.2f}",13,col,True)
    line((44,640,1105,640))
    t(43,669,"Only nonconstant harmonics are shown. Shifts preserve the velocity spectrum and the phase relations within each band.",15,GREY)
    image.save(dest)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
