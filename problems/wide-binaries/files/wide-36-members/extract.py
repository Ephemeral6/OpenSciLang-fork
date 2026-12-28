"""Compare membership using text order and separately using word positions."""
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import re
import sys

import pdfplumber
from pypdf import PdfReader

from member_data import ST,ARCH,OTHER,PDF_HASH,catalog,key,write


def from_text(path,pages):
    doc=PdfReader(path)
    result={}
    for i in pages:
        for line in doc.pages[i].extract_text().splitlines():
            m=re.match(r"^(\d+) (\d{13,})[,/](\d{13,}) (.*)$",line)
            if m:
                pair=key(m[2],m[3])
                assert pair not in result
                result[pair]=(int(m[1]),int("None" not in m[4]))
    return result


def from_positions(path,pages,early):
    result={}
    labels={}
    fields={}
    with pdfplumber.open(path) as pdf:
        for i in pages:
            words=pdf.pages[i].extract_words(x_tolerance=1.2,y_tolerance=1.2)
            for w in words:
                m=re.fullmatch(r"(\d{13,})[/,](\d{13,})",w["text"])
                if not m:
                    continue
                pair=key(*m.groups())
                line=sorted((t["x0"],t["text"]) for t in words if abs(t["top"]-w["top"])<2)
                idx=[int(t) for x,t in line if x<54 and t.isdigit()]
                flag=[t for x,t in line if 541<x<544]
                assert len(idx)==len(flag)==1 and pair not in result
                assert flag[0].startswith("None") or flag[0][0].isdigit()
                result[pair]=(idx[0],int(not flag[0].startswith("None")))
                if early:
                    labels[pair]="".join(t for x,t in line if x>541)
                    assert re.fullmatch(r"None|[1-6](,[1-6])*",labels[pair]),(pair,labels[pair])
                    def col(lo,hi):
                        return "".join(t for x,t in line if lo<x<hi).replace("−","-")
                    s=[col(218,249),*col(310,375).split("±"),*col(378,427).split("±")]
                    assert len(s)==5,(idx,line)
                    fields[pair]=tuple(map(Decimal,s))
    return result,labels,fields


def main(inputs,pdfs,dest):
    base=catalog(inputs,ARCH)
    assert list(base)==list(catalog(inputs,OTHER))
    st=catalog(inputs,ST)
    assert set(st)<=set(base)
    versions=[]
    old=[]
    columns="d_M_pc vr_kms vr_sigma_kms vobs_over_vesc vobs_vesc_err".split()
    for n,expected in enumerate(PDF_HASH,1):
        path=pdfs/f"2601.21728v{n}.pdf"
        assert sha256(path.read_bytes()).hexdigest()==expected
        pages=[7,8] if n<=2 else [9,10,11]
        text=from_text(path,pages)
        pos,labels,fields=from_positions(path,pages,n<=2)
        assert text==pos and set(text)==set(base)
        assert all(text[p][0]==i for i,p in enumerate(base,1))
        included={p for p,(i,keep) in text.items() if keep}
        assert len(included)==36
        print(n,len(text),"matched, ST only",sorted(text[p][0] for p in set(st)-included),
              "paper only",sorted(text[p][0] for p in included-set(st)))
        versions.append(included)
        if n<=2:
            for pair,t in st.items():
                assert int(t["chae_id"])==text[pair][0]
                same=[fields[pair][j]==Decimal(t[k]) for j,k in enumerate(columns)]
                assert all(same),(t["chae_id"],fields[pair],same)
            diff=[(text[p][0],labels[p],st[p]["merits"]) for p in st if labels[p]!=st[p]["merits"]]
            print("five printed fields agree on",len(st),"merit mismatches",diff)
            old.append((labels,fields))
    assert old[0]==old[1]
    assert versions[0]==versions[1] and versions[2]==versions[3]==versions[4]
    dest.mkdir(parents=True,exist_ok=True)
    write(dest/"membership.csv","id gaia_a gaia_b st v1 v2 v3 v4 v5 label_v2 label_st",
          ([i,*p,int(p in st),*[int(p in v) for v in versions],
            old[1][0][p] if p in st and old[1][0][p]!=st[p]["merits"] else "",
            st[p]["merits"] if p in st and old[1][0][p]!=st[p]["merits"] else ""]
           for i,p in enumerate(base,1)))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
