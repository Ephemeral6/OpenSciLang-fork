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


def compare(folder):
    pic,txt,line,dot,box=canvas(1090,575)
    txt(32,34,"The ordinate scale and the zero crossing are separate tests",24,INK,True)
    txt(32,69,"Linear spin waves in the square lattice    /    Comparison with Schulz et al., Fig. 15",15,GREY)
    txt(32,118,"A   Seven interior vertices",19,INK,True)
    txt(547,118,"B   Collinear intercept at fixed Δg = 0.05",18,INK,True)
    yy=lambda t:421-350*t
    for j in range(4):
        y=yy(.2*j)
        line((84,y,496,y))
        txt(68,y,f"{.2*j:.1f}",14,GREY,anchor="rm")
    for i,r in enumerate(rows(folder,"vertices_sample")):
        x=102+62*i
        txt(x,444,f"{float(r['g']):.2f}",14,GREY,anchor="mm")
        a,b,c=[yy(float(r[k])) for k in ("spin_half","twice","ordinate")]
        line((x,a,x,c),FAINT,2)
        box((x-4,a-4,x+4,a+4),ORANGE)
        dot(x,b,7,AQUA)
        dot(x,b,5,WHITE)
        dot(x,c,3,INK)
    txt(197,172,"Néel",14,INK,True,"mm")
    txt(415,172,"Collinear",14,INK,True,"mm")
    txt(273,470,"Coupling g",14,GREY,anchor="mm")
    box((46,498,54,506),ORANGE)
    txt(65,502,"m as printed",14)
    dot(215,502,7,AQUA)
    dot(215,502,5,WHITE)
    txt(230,502,"2m",14)
    dot(313,502,3,INK)
    txt(329,502,"Figure ordinate",14)
    right=lambda t:421-(t-.510)*6490
    for j in range(5):
        y=right(.51+j*.01)
        line((622,y,1043,y))
        txt(610,y,f"{.51+j*.01:.2f}",14,GREY,anchor="rm")
    vals=[v for v in rows(folder,"spacing") if v["side"]=="C" and float(v["step"])==.05]
    curve=rows(folder,"intercepts")[1]
    xvals=[]
    for i,v in enumerate(vals):
        x=643+i*74
        y=right(float(v["crossing"]))
        txt(x,444,"Limit" if v["n"]=="limit" else v["n"],14,GREY,anchor="mm")
        xvals+=[x,y]
    # The last value is a limit at infinite momentum resolution.
    line(xvals[:-2],ORANGE,2)
    for i in range(0,len(xvals),2):
        dot(xvals[i],xvals[i+1],5,ORANGE)
    for k,c,s,delta in [("axis_intercept",INK,"Plotted intercept",23),
                        ("continuum_hi",AQUA,"Continuum zero", -20)]:
        y=right(float(curve[k]))
        for x in range(622,1041,15):
            line((x,y,x+8,y),c,1)
        txt(1035,y+delta,s+"   "+format(float(curve[k]),".5f"),14,c,True,"rm")
    txt(835,470,"Momentum midpoints per direction",14,GREY,anchor="mm")
    dot(695,502,5,ORANGE)
    txt(710,502,"Intersection of the first segment",14)
    box((0,533,1090,575),BG)
    txt(32,554,"Panel B illustrates a sampling effect. The original authors’ numerical grid is unknown.",15,GREY)
    return pic


if __name__=="__main__":
    compare(Path(sys.argv[1])).save(sys.argv[2])
