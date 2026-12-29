"""Read the short dashes of figure 15, not the finite-size series.
Only summary measurements go in the public outputs.
"""
from pathlib import Path
import sys,hashlib
import logging,math,csv
import pypdf
from pypdf import PdfReader
logging.getLogger("pypdf").setLevel(logging.ERROR)

SHA="65de46339a0fd7eafd34bae4e3da324bd0c6c0e1921ac63307138f9ae4ac2ec7"
X0,X1,Y0,Y1=1987.09,4793.08,2075.39,4227.93
SX,SY=3/(X1-X0),1/(Y1-Y0)
WIDTH=4.48446
SHORT={"N":range(702,724),"C":range(802,823)}


def traces(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    reader=PdfReader(path)
    page=reader.pages[48]
    ops=page.get_contents().operations
    segments=[]
    curr=[]
    width=None
    for i,(a,op) in enumerate(ops):
        if op==b"w":
            width=float(a[0])
        elif op in (b"m",b"l",b"c"):
            curr.append(tuple(map(float,a)))
        elif op==b"f":
            curr=[]
        elif op==b"S":
            segments.append((width,curr))
            curr=[]
    assert len(segments)==823
    return segments


def norm(pt):
    x,y=pt
    return (x-X0)*SX-1,(y-Y0)*SY


def length(path):
    return sum(math.dist(a,b) for a,b in zip(path,path[1:]))


def audit(ss):
    limits = [(381,(X0,X1,Y0,Y0)),(475,(X0,X0,Y0,Y1)),
              (556,(X0,X1,Y1,Y1)),(588,(X1,X1,Y0,Y1))]
    for index,xy in limits:
        wd,pts=ss[index]
        x,y=zip(*pts)
        assert (min(x),max(x),min(y),max(y))==xy and wd>7
    xticks=[]
    yticks=[]
    for wd,pts in ss[381:588]:
        x=[p[0] for p in pts]
        y=[p[1] for p in pts]
        if max(x)==min(x) and min(y)==Y0 and 30<max(y)-Y0<62:
            xticks.append((x[0]-X0)*SX-1)
        if min(x)==X0 and 60<max(x)-X0<62 and max(y)==min(y):
            yticks.append((y[0]-Y0)*SY)
    assert len(xticks)==31 and len(yticks)==6
    ex=max(abs(x-(-1+j/10)) for j,x in enumerate(sorted(xticks)))
    ey=max(abs(y-j/5) for j,y in enumerate(sorted(yticks)))
    print("tick errors",ex,ey)
    assert max(ex,ey)<1e-5
    legend=[length(ss[i][1]) for i in (669,701,764)]
    print("legend",legend,"width",WIDTH*SX,WIDTH*SY)
    assert 68<legend[0]<70 and legend[1]>150 and 46<legend[2]<47
    for side,rng in SHORT.items():
        sizes=[length(ss[j][1]) for j in rng if not (side=="N" and j==723)]
        print(side,len(sizes),min(sizes),max(sizes))
        assert all(abs(v-legend[2])<0.65 for v in sizes)
        previous=None
        for j in rng:
            w,pts=ss[j]
            assert abs(w-WIDTH)<1e-5 and len(pts) in (2,3)
            if previous is not None:
                assert 66<math.dist(previous,pts[0])<71
            previous=pts[-1]
    # Negative style check on the long-dash branch away from clipping.
    assert all(length(ss[j][1])>65 for j in range(610,632))
    return ex,ey


def extract(path,folder):
    ss=traces(path)
    audit(ss)
    folder.mkdir(parents=True,exist_ok=True)
    # Private intermediate containing geometry only, not redistributed.
    with (folder/"vertices.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["side","stroke","part","g","height","interior","grid","fit"])
        for side,rng in SHORT.items():
            for j in rng:
                pts=ss[j][1]
                for i,pt in enumerate(pts):
                    x,y=norm(pt)
                    inner=int(0<i<len(pts)-1)
                    grid=round(x*20)/20
                    if inner:
                        assert abs(x-grid)<1e-5
                    use=(0<=grid<=.30 if side=="N" else .70<=grid<=1)
                    writer.writerow([side,j,i,x,y,inner,grid,int(inner and use)])
    print("verified geometry",pypdf.__version__)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    source=Path(sys.argv[1])
    if not source.exists():
        from urllib.request import urlopen
        with urlopen("https://arxiv.org/pdf/cond-mat/9402061v2",timeout=60) as h:
            contents=h.read(2**21)
        assert hashlib.sha256(contents).hexdigest()==SHA
        source.write_bytes(contents)
    extract(source,Path(sys.argv[2]))
