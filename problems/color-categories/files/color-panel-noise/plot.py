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

def main(root,file):
    img,text,line,dot,rect=canvas(1070,782)
    data=rows(root,"signal")
    s=data[0]
    noise=1.e6*float(s["test_noise"])
    text(40,44,"How much error comes from testing on five speakers?",26,INK,True)
    text(40,83,"World Color Survey  /  79 languages  /  240 perimeter contrasts  /  equal language weights",16,GREY)
    line((40,107,1028,107))
    text(40,141,"Mean squared error  × 10⁻⁶",18,INK,True)
    rect((524,133,541,149),AQUA)
    text(551,141,"Adjusted loss",14,INK)
    rect((728,133,745,149),FAINT)
    text(755,141,"Estimated test variation",14,INK)
    for i,(key,label) in enumerate((("F","Fitted baseline F"),("zero","Predict zero"),
                                    ("P","Fitted model P"),("direct","Direct donor mean"))):
        x=248
        y=192+52*i
        l=1.e6*float(s[key])
        text(40,y,label,16,INK,key=="direct")
        point=x+(l-noise)*.52
        end=x+l*.52
        rect((x,y-16,point,y+16),AQUA)
        rect((point,y-16,end,y+16),FAINT)
        text(point-9,y,f"{l-noise:.2f}",14,WHITE,True,"rm")
        text((point+end)/2,y,f"+ {noise:.2f}",14,GREY,True,"mm")
        text(end+10,y,f"{l:.2f}",15,INK,True)
    text(40,397,"The same estimated test variance is subtracted from each model. Donor samples stay finite.",15,GREY)
    line((40,428,1028,428))
    text(40,464,"Estimated signal by lightness range",19,INK,True)
    cols=(AQUA,ORANGE,"#3D5577")
    for x,col,label in zip((248,463,745),cols,("Grand mean","Between regions","Within regions")):
        rect((x,496,x+15,511),col)
        text(x+25,504,label,15,INK)
    labels=("All windows","Lightest  B–D","Middle  C–H","Darkest  G–I")
    for j,(i,label) in enumerate(zip((0,2,1,3),labels)):
        z=data[i]
        y=549+46*j
        text(40,y,label,16,INK,i==0)
        x=248
        for k,col in zip(("common_fraction","regional_fraction","within_fraction"),cols):
            pct=float(z[k])*100
            end=x+pct*7.76
            rect((x,y-16,end,y+16),col)
            text((x+end)/2,y,f"{pct:.1f}%",
                 10 if pct<6 else 12 if pct<11 else 14,WHITE,True,"mm")
            x=end
    text(40,746,"Percentages are ratios of estimates. The adjustment assumes independent respondents within language.",14,GREY)
    img.save(file)


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2])
