"""Independent text-order and coordinate extraction of the two rotated tables."""
from hashlib import sha256
from pathlib import Path
import csv
import re
import sys

from pypdf import PdfReader
import pdfplumber


def headers(path):
    assert sha256(path.read_bytes()).hexdigest()=="195cc5c798c55cf35245b0ecf964910d3f38ec873b282026c6b25822c8740726"
    doc=PdfReader(path)
    first={}
    second={}
    with pdfplumber.open(path) as f:
        for page in (10,11):
            for line in doc.pages[page].extract_text().splitlines():
                start=re.match(r"^(\d+) ",line)
                if not start:
                    continue
                line=line.replace("−","-")
                acc=re.findall(r"-(\d{1,2}\.\d\d)\+",line)
                gamma=re.findall(r"(-?\d\.\d\d)\+\d\.\d\d-\d\.\d\d$",line)
                assert acc and (page==10 or len(gamma)==1)
                first[page,int(start[1])]=(-float(acc[0]),float(gamma[0]) if page==11 else None)
            # Rotated tables. Text runs from bottom to top in the source.
            w=f.pages[page].extract_words(x_tolerance=.9,y_tolerance=.95)
            fields=[(x["x0"],x["top"],x["text"][::-1].replace("−","-")) for x in w]
            for x,y,s in fields:
                if not (s.isdigit() and 1<=int(s)<=32 and
                        ((page==10 and 700<y<713) or (page==11 and 669<y<679))):
                    continue
                row=[(t,r) for z,t,r in fields if abs(z-x)<.5]
                def pick(center):
                    vals=[float(v) for t,v in row if abs(t-center)<5]
                    assert len(vals)==1,(page,s,center,row)
                    return vals[0]
                vals=(pick(229),None) if page==10 else (pick(311),pick(121))
                assert (page,int(s)) not in second
                second[page,int(s)]=vals
    if first!=second:
        print([(k,first[k],second.get(k)) for k in first if first[k]!=second.get(k)])
    assert len(first)==64 and first==second
    return first


def run(pdf,out):
    h=headers(pdf)
    out.mkdir(parents=True,exist_ok=True)
    for n in (10,11):
        print(n+1,[i for i in range(1,33) if h[n,i][0]<-9])
    with (out/"printed.csv").open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow("pilot logg_fixed logg_general median".split())
        for i in range(1,33):
            writer.writerow([i,h[10,i][0],*h[11,i]])


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
