"""Render an original chart of the numerical summaries. No paper artwork."""
from importlib.util import find_spec
from pathlib import Path
import sys
from PIL import Image, ImageDraw, ImageFont

INK, GREY = "#182E43", "#455D74"
AQUA, ORANGE, FAINT = "#006A6F", "#AB441B", "#DBE6EC"
BG, WHITE = "#F2F7FA", "#FFFFFF"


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


def main(destination):
    a,W,h = .86,9.9,.9
    q = 5/4
    s = sum(q**j for j in range(12))
    g,k = s/(s-1), 1.384611664
    w = [q**j/s for j in range(12)]
    image,text,line,dot,rect = canvas(1050,675)
    text(40,44,"Twelve cutoffs keep mean density at or above target",27,INK,True)
    text(40,82,"Same inner density factor 1.01879 and lattice factor 1.38461   ·   Required gap 0.86",18,GREY)
    x = lambda t: 105+900*(t+.32)/11.35
    y = lambda z: 584-(z-.88)*475
    text(40,136,"A",18,AQUA,True)
    text(72,136,"Probability of choosing each cutoff radius",18,INK,True)
    line([x(-.32),254,x(11.03),254])
    for j,p in enumerate(w):
        u=x(h*j)
        v=254-360*p
        rect([u-14,v,u+14,254],AQUA)
        text(u,v-14,f"{p*100:.1f}%",14,GREY,anchor="mm")
    text(40,300,"B",18,AQUA,True)
    text(72,300,"Expected density / target",18,INK,True)
    for l,word,col in [(450,"Geometric weights",AQUA),(745,"Uniform cutoff",ORANGE)]:
        line([l,300,l+33,300],col,3)
        text(l+44,300,word,16,col,True)
    for z in [.9,1,1.1,1.2,1.3,1.4]:
        line([x(-.32),y(z),x(11.03),y(z)],FAINT if z!=1 else INK,1 if z!=1 else 2)
        text(79,y(z),f"{z:.1f}",15,INK if z==1 else GREY,z==1,"rm")
    # Flat density model before any optional thinning or upward rounding of counts.
    def uniform(t):
        f=lambda v:min(1,max(0,v/W))
        return g*(1-f(t))+k*f(t-a)
    for left,right in zip([-.32,0,a,W,W+a],[0,a,W,W+a,11.03]):
        line([x(left),y(uniform(left)),x(right),y(uniform(right))],ORANGE,3)
    prev,cursor = g,-.32
    for j in range(12):
        at=j*h
        after=prev-g*w[j]
        end=after+k*w[j]
        line([x(cursor),y(prev),x(at),y(prev),x(at),y(after),x(at+a),y(after),
              x(at+a),y(end)],AQUA,3)
        dot(x(at),y(after),3,AQUA)
        cursor,prev=at+a,end
    line([x(cursor),y(prev),x(11.03),y(prev)],AQUA,3)
    dot(x(a),y(uniform(a)),4,ORANGE)
    text(x(a)+14,y(uniform(a))+15,f"{uniform(a):.3f}",14,ORANGE,True)
    text(x(6),y(1)+23,"Required density",15,INK,True)
    for j in range(12):
        u=x(j*h)
        text(u,603,f"{j*h:.1f}",14,GREY,anchor="mm")
    text(537,645,"Radius above 36.1, in units of the potential minimum",16,GREY,anchor="mm")
    image.save(destination,optimize=True)


if __name__=="__main__":
    main(Path(sys.argv[-1]))
