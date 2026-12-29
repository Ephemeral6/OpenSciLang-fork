"""Extract only the black trace used in the comparison. Do not redistribute
the PDF or the extracted raw artwork. The trace stays in the scratch directory.
"""
from pathlib import Path
import csv
import hashlib
import sys

from pypdf import PdfReader


def paths(page):
    # File-specific translation-only graphics state. Reject any other affine map.
    stack=[]
    x=y=0.
    width=1.
    colour=None
    poly=[]
    output=[]
    for operands,cmd in page.get_contents().operations:
        if cmd==b"q":
            stack.append((x,y,width,colour))
        elif cmd==b"Q":
            x,y,width,colour=stack.pop()
        elif cmd==b"cm":
            a,b,c,d,e,f=map(float,operands)
            assert (a,b,c,d)==(1.,0.,0.,1.)
            x+=e
            y+=f
        elif cmd==b"w":
            width=float(operands[0])
        elif cmd in (b"G",b"RG",b"K"):
            colour=tuple(map(float,operands))
        elif cmd in (b"m",b"l"):
            u,v=map(float,operands)
            if cmd==b"m":
                poly=[]
            poly.append((x+u,y+v))
        elif cmd==b"S":
            output.append((colour,width,poly))
            poly=[]
    return output


def extract(source,out):
    assert hashlib.sha256(source.read_bytes()).hexdigest()=="c7ef45dd579435e2fdc943541b56ce480923c9961954277a77eb0bc2116f8156"
    page=PdfReader(source).pages[5]
    objects=paths(page)
    black=[item for item in objects if item[0]==(0.,0.,0.) and len(item[2])>100]
    (color,width,q),=black
    assert len(q)==1014
    a,top=objects[5][2][0]
    b,low=objects[6][2][0]
    assert abs(b-a-246.810)<1.e-7 and abs(top-low-166.664)<1.e-7
    unit=.007/(top-low)
    with out.open("w",encoding="utf8",newline="") as f:
        z=csv.writer(f,lineterminator="\n")
        z.writerow(["y","value","width"])
        for x,y in reversed(q):
            z.writerow([(x-a)/(b-a),.004+(y-top)*unit,width*unit])
    print(len(q),width*unit)


def preprint(source,out):
    from pypdf.generic import ContentStream
    assert hashlib.sha256(source.read_bytes()).hexdigest()=="ef024be38f58affdc285a6fadbd908ed7a5392791a469bcb2e4c99e276c7d805"
    pdf=PdfReader(source)
    pic=pdf.pages[3]["/Resources"]["/XObject"]["/Im1"].get_object()
    ops=ContentStream(pic,pdf).operations
    assert ops[8][1]==b"re"
    left,bottom,span,tall=map(float,ops[8][0])
    assert (left,bottom,span,tall)==(395.,410.,3487.5,2355.)
    # The plot frame and trace share the same 0.1 scale.
    q=[]
    black=[]
    width=0.
    colour=None
    for args,key in ops:
        if key==b"w":
            width=float(args[0])
        elif key in (b"RG",b"G"):
            colour=tuple(map(float,args))
        elif key==b"m":
            q=[tuple(map(float,args))]
        elif key==b"l":
            q.append(tuple(map(float,args)))
        elif key==b"S" and len(q)>100 and colour==(0.,):
            black.append((width,q))
    (stroke,line),=black
    assert len(line)==1024
    with out.open("w",encoding="utf8",newline="") as f:
        z=csv.writer(f,lineterminator="\n")
        z.writerow(["y","value","width"])
        for x,y in reversed(line):
            z.writerow([(x-left)/span,-.003+(y-bottom)*.007/tall,stroke*.007/tall])
    print("preprint",len(line),stroke*.007/tall)


if __name__=="__main__":
    root=Path(sys.argv[3])
    root.mkdir(parents=True,exist_ok=True)
    extract(Path(sys.argv[1]),root/"trace.csv")
    preprint(Path(sys.argv[2]),root/"early.csv")
