"""Extract the printed v5 Table 2 Gamma summaries with two PDF readers.
Input identifiers and flags come from the companion membership audit.
"""
from pathlib import Path
from hashlib import sha256
import re
import sys
import pdfplumber
from pypdf import PdfReader

BASE=Path(__file__).resolve().parent.parent/"wide-36-members"
sys.path.insert(0,str(BASE))
from member_data import PDF_HASH,rows,write


def table(path):
    assert sha256(path.read_bytes()).hexdigest()==PDF_HASH[4]
    doc=PdfReader(path)
    first={}
    second={}
    with pdfplumber.open(path) as pdf:
        for i in [9,10,11]:
            for line in doc.pages[i].extract_text().splitlines():
                m=re.match(r"^(\d+) (\d{13,}),(\d{13,}) (.*)$",line)
                if not m:
                    continue
                ident=(int(m[1]),m[2],m[3])
                stripped=m[4].replace("−","-").replace(" ","")
                trio=re.findall(r"(-?\d\.\d{3})\+(\d\.\d{3})-(\d\.\d{3})",stripped)
                assert len(trio)==1 and ident not in first
                first[ident]=tuple(map(float,trio[0]))
            words=pdf.pages[i].extract_words(x_tolerance=1.2,y_tolerance=1.2)
            for w in words:
                m=re.fullmatch(r"([0-9]{13,}),([0-9]{13,})",w["text"])
                if not m:
                    continue
                line=sorted((v["x0"],v["top"]-w["top"],v["text"].replace("−","-"))
                            for v in words if abs(v["top"]-w["top"])<5)
                idx=[s for x,y,s in line if x<54 and s.isdigit() and abs(y)<2]
                assert len(idx)==1
                ident=(int(idx[0]),*m.groups())
                mid="".join(s for x,y,s in line if 460<x<480)
                upper="".join(s for x,y,s in line if 480<x<510 and y<0)
                lower="".join(s for x,y,s in line if 480<x<510 and y>0)
                assert ident not in second and upper.startswith("+") and lower.startswith("-")
                second[ident]=(float(mid),float(upper),-float(lower))
    ids=[(int(t["id"]),t["gaia_a"],t["gaia_b"]) for t in rows(BASE/"membership.csv")]
    assert len(ids)==len(first)==75 and first==second and set(ids)==set(first)
    return {k[0]:first[k] for k in ids}


def main(path,fit,dest):
    published=table(path)
    results=[]
    for t in rows(fit/"local_summary.csv"):
        if t["model"]!="axis":
            continue
        i=int(t["id"])
        m,u,l=published[i]
        median,up,lo=[float(t[k]) for k in ["median","q975","q025"]]
        # Table 2 specifies half the 95% displacements, whereas the
        # consolidated estimate in the text explicitly specifies 95.4%.
        results.append([i,median,median-m,(up-median)/2-u,(median-lo)/2-l,
                        float(t["upper_half"])-u,float(t["lower_half"])-l])
    assert len(results)==75
    dest.mkdir(parents=True,exist_ok=True)
    write(dest/"table2.csv","id inferred difference upper95_difference lower95_difference "
          "upper954_difference lower954_difference",results)
    print("Both readers agree on 75 triples, maximum median offset",max(abs(t[2]) for t in results))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
