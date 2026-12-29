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

def main(root,output):
    img,text,line,dot,rect=canvas(1090,781)
    langs=sorted(rows(root,"languages"),key=lambda r:float(r["gain"]))
    shifts=rows(root,"rotations")
    overall=rows(root,"regions")[-1]
    text(46,40,"Other regions improve predictions in 67 of 79 languages",26,INK,True)
    text(46,80,"World Color Survey  /  600 adjacent pairs  /  five training and five disjoint test speakers",16,GREY)
    line((46,105,1044,105))
    text(46,140,"MSE reduction per language  × 10⁻³",18,INK,True)
    text(1043,140,"Positive favours the extra pair information",15,AQUA,True,"rm")
    x=lambda i:100+11.9*i
    y=lambda v:359-v*40
    for tick in range(5):
        line((94,y(tick),1036,y(tick)),FAINT if tick else GREY)
        text(76,y(tick),str(tick),14,GREY,False,"rm")
    for i,r in enumerate(langs):
        val=float(r["gain"])*1000
        rect((x(i)-4,min(y(val),y(0)),x(i)+4,max(y(val),y(0))),AQUA if val>0 else ORANGE)
    ym=y(float(overall["gain"])*1000)
    for j in range(96,1032,9):
        line((j,ym,j+4,ym),INK,1)
    text(100,ym-20,f'Mean reduction   {1000*float(overall["gain"]):.3f}',15,INK,True)
    text(100,398,"Amuzgo   −0.321",14,ORANGE,True)
    text(982,183,"Sursurunga   +4.535",14,AQUA,True,"rm")
    text(1037,398,"Ordered by improvement",14,GREY,False,"rm")
    line((46,424,1044,424))
    text(46,460,"Mean reduction across languages by hue displacement  × 10⁻³",18,INK,True)
    x=lambda k:105+23.5*(k+20)
    y=lambda a:645-154*a
    for a in (-.25,0,.25,.5,.75):
        line((105,y(a),1022,y(a)),GREY if not a else FAINT)
        text(88,y(a),f"{a:.2f}",14,GREY,False,"rm")
    for i in (-20,-10,0,10,19):
        text(x(i),714,str(i).replace("-","−"),14,GREY,False,"mm")
    for case,color in (("together",ORANGE),("J_only",AQUA)):
        val={int(z["shift"]):float(z["gain"])*1000 for z in shifts if z["case"]==case}
        data=[(x(i),y(val[i%40])) for i in range(-20,20)]
        for (a,b),(c,d) in zip(data,data[1:]):
            line((a,b,c,d),color,2)
        for xx,yy in data:
            if case=="together":
                rect((xx-2,yy-2,xx+2,yy+2),color)
            else:
                dot(xx,yy,2,color)
    dot(x(0),y(val[0]),5,INK)
    text(x(0)+15,y(val[0]),"Aligned   +0.875",15,INK,True)
    rect((128,516,137,525),ORANGE)
    text(151,521,"Move all donor features",14,ORANGE,True)
    dot(132,554,5,AQUA)
    text(151,554,"Move pair information only",14,AQUA,True)
    text(556,751,"Horizontal shift in chart columns, wrapping around the hue circle",15,GREY,False,"mm")
    img.save(output)


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2])
