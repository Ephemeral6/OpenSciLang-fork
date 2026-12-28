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

def main(out,dest):
    import numpy as np
    image,t,line,dot,rect=canvas(1170,696)
    t(45,45,"Short-wave energy around two near-wall rings",30,bold=True)
    t(46,87,"Pipe case G, one cross-section. Fixed predictions use the near-wall gradient and long-time azimuthal spectra.",17,GREY)
    t(46,146,"A    Angular variation at L⁺ = 200",19,bold=True)
    t(687,146,"B    Error across all six filters",19,bold=True)
    for x,lab,col in [(47,"Measured",INK),(214,"Wall gradient",AQUA),(418,"Velocity proxy",ORANGE)]:
        line((x,184,x+30,184),col,3)
        t(x+39,184,lab,15,col,True)
    for x,lab,col in [(686,"Wall gradient",AQUA),(880,"Velocity proxy",ORANGE)]:
        dot(x+5,184,4,col)
        t(x+21,184,lab,15,col,True)
    modes,scores=rows(out,"modes"),rows(out,"scores")
    phi=np.linspace(0,2*np.pi,721)
    basis=np.exp(1j*np.outer(phi,np.arange(1,5)))
    for i,ring in enumerate(("17","21")):
        data=[x for x in modes if x["ring"]==ring and float(x["L"])==200 and int(x["mode"])<=4]
        a=[x for x in scores if x["ring"]==ring and x["variant"]=="main"]
        y=300+i*188
        t(45,y-77,"y⁺ = %.2f"%float(a[0]["yplus"]),15,INK,True)
        for h in (-2,0,2):
            line((93,y-h*30,613,y-h*30),GREY if h==0 else FAINT)
            t(82,y-h*30,str(h),13,GREY,anchor="rm")
        def vector(name):
            return np.array([complex(float(x[name+"_re"]),float(x[name+"_im"])) for x in data])
        r=data[0]
        factor=2*float(r["H"])+float(r["Y"])+float(r["J"])
        for vals,col in ((vector("q"),INK),(factor*vector("T")/2,AQUA),
                         (factor*vector("v")/float(r["response"]),ORANGE)):
            v=2*(basis @ vals).real
            assert max(abs(v))<2.8
            line(np.column_stack([np.linspace(93,613,len(v)),y-v*30]).ravel(),col,2)
        for h in (0,.25,.5):
            level=y+65-263*h
            line((729,level,1106,level))
            t(714,level,f"{h:.2f}",14,GREY,anchor="rm")
        for j,row in enumerate(a):
            x=796+j*123
            for off,key,col in [(-13,"full",AQUA),(13,"u_proxy",ORANGE)]:
                val=float(row[key])
                rect((x+off-10,y+65-263*val,x+off+10,y+65),col)
                if j==2:
                    t(x+off+(-3 if off<0 else 3),y+53-263*val,f"{val:.3f}",13,col,True,
                      anchor="rm" if off<0 else "lm")
            if i==1:
                t(x,575,row["K"],15,GREY,anchor="mm")
    for j in range(5):
        t(93+130*j,575,str(90*j)+"°",14,GREY,anchor="mm")
    t(90,608,"First four harmonics, mean removed",15,GREY)
    t(735,608,"Highest angular harmonic included",15,GREY)
    line((45,634,1125,634))
    t(45,660,"Error is normalized by the power of the energy fluctuations in the selected modes. A score of 1 equals predicting zero.",15,GREY)
    image.save(dest)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
