"""Fit the December pairs and two one-station switches on the published data."""
from pathlib import Path
from itertools import combinations
from io import StringIO
import csv
import sys
import subprocess
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"qbo-monotone-margin"))
from boxes import inputs, write, read, sets

REF=(201512,201912)
TEST=(201812,202212)
SEP=201309
EXTRA="IDM00096237"
G2=6307523532
G3=10084189155


def batch(executable,g,tests):
    order=sorted(g)
    lines=[f"{len(g)} {len(tests)}"]
    for m in order:
        lines.append(f"{m} {len(g[m])}")
        for s in sorted(g[m]):
            lines.append(" ".join(map(str,g[m][s])))
    lines.extend(f"{order.index(a)} {order.index(b)}" for a,b in tests)
    out=subprocess.run([str(executable.resolve())],check=True,text=True,capture_output=True,
                       input="\n".join(lines)+"\n")
    rows=list(csv.DictReader(StringIO(out.stdout)))
    assert len(rows)==4*len(tests)
    return rows


def pools(root):
    data={key:{int(m.replace("-","")):s for m,s in tree.items()}
          for key,tree in inputs(root).items()}
    full,wide=data["eligible"],data["issue"]
    assert all(set(x.items())<=set(wide[m].items()) for m,x in full.items())
    assert set(wide[SEP])-set(full[SEP])=={EXTRA}
    assert all(full[m]==wide[m] for m in TEST)
    data["add"]={**full,SEP:wide[SEP]}
    data["drop"]={**wide,SEP:full[SEP]}
    return data


def summary(values):
    matched=[]
    counts=[]
    for key in ("eligible","issue"):
        table=values[key]
        assert table[REF]==[G3,0,G2,G3]
        for (a,b),v in table.items():
            if b-a==400 or 0<v[0]==v[3]:
                matched.append(dict(pool=key,one=a,two=b,four_year=int(b-a==400),
                                    saturated=int(0<v[0]==v[3]),
                                    g1=v[1],g2=v[2],g3=v[3],unlimited=v[0]))
        for subset,ok in [("all",lambda t:True),
                          ("neither",lambda t:set(t).isdisjoint(REF)),
                          ("matched",lambda t:t[1]-t[0]==400),
                          ("other_matched",lambda t:t[1]-t[0]==400 and t!=REF)]:
            part=[v for t,v in table.items() if ok(t)]
            for k in [1,2,3,0]:
                x=[v[k] for v in part]
                ref=table[REF][k]
                counts.append(dict(pool=key,subset=subset,boxes=k,n=len(x),
                                   fit=sum(j>0 for j in x),
                                   above=sum(j>ref for j in x),
                                   tied_positive=sum(j==ref and j>0 for j in x),
                                   saturated=sum(0<v[k]==v[0] for v in part)))
    return matched,counts

def experiment(root,executable,out):
    data=pools(root)
    prior=read(root.parent/"qbo-month-placebos"/"december.csv")
    results=[]
    values={}
    anchors=[]
    switches=[]
    for key,g in data.items():
        pairs=list(combinations([m for m in sorted(g) if m%100==12],2)) if key in ("eligible","issue") else [TEST]
        rows=batch(executable,g,pairs)
        table={pair:[None]*4 for pair in pairs}
        values[key]=table
        for row in rows:
            a,b,k,v=map(int,[row[j] for j in ("one","two","boxes","gap")])
            results.append(dict(pool=key,**row))
            assert table[a,b][k] is None
            table[a,b][k]=v
            sites=[g[m][s] for m in (a,b) for s in sorted(g[m])]
            for i,mask in enumerate(map(int,row["witness"].split()),1):
                cut=tuple(min(sites[j][l] for j in sets(mask)) for l in range(4))
                anchors.append(dict(pool=key,one=a,two=b,boxes=k,number=i,
                                    u30=cut[0],u50=cut[1],minus40=cut[2],D=cut[3]))
        if len(pairs)>1:
            assert len(pairs)==136
            known=[r for r in prior if r["pool"]==key]
            assert len(known)==len(pairs)
            for r in known:
                v=table[int(r["one"]),int(r["two"])][0]
                for tag,level in zip(("zero","five_cm","open","closed"),(0,3000000000,G3-1,G3)):
                    assert (v>level)==bool(int(r[tag]))
    testcuts=[(r["u30"],r["u50"],r["minus40"],r["D"]) for r in anchors
              if r["pool"]=="eligible" and (r["one"],r["two"])==TEST and r["boxes"]==2]
    for key,g in data.items():
        v=values[key][TEST]
        for d in [0,values["eligible"][TEST][2]-1]:
            false=[]
            for m,x in g.items():
                hits=[s for s,y in x.items() if any(all(a<=b+d for a,b in zip(cut,y)) for cut in testcuts)]
                if m==SEP:
                    switches.append(dict(pool=key,shift=d,n=len(x),votes=len(hits),
                                         added_fires=int(EXTRA in hits),g2=v[2],g3=v[3],unlimited=v[0]))
                if m in TEST:
                    assert 2*len(hits)>len(x)
                elif 2*len(hits)>len(x):
                    false.append(m)
            assert false==([SEP] if EXTRA in g[SEP] else [])
    matched,counts=summary(values)
    for file,table in (("endpoints",results),("anchors",anchors),("special",matched),
                       ("counts",counts),("switch",switches)):
        write(out,file,table)
    print(len(results),"optima",len(anchors),"corners")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    experiment(*map(Path,sys.argv[1:4]))
