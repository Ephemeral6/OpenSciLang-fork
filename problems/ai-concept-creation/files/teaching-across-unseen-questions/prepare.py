"""Rebuild the anonymized curve panels from the UCI airfoil data (CC BY 4.0).
Brooks, Pope and Marcolini (1989), doi:10.24432/C5VW2C. See guide.md.
No code in the source archive is executed. Input rows are treated as numbers.
"""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict, Counter
import json,random,zipfile,argparse,math
from decimal import Decimal as D

INPUT_DIGEST="74c75fd71783f1e6b71f8a622b993dc592897a97cd689c5090a07147a1b097b3"
GRID=(800,1000,1250,1600,2000,2500,3150,4000)
HEADER="x1,x2,x3,x4,y1,y2,y3,y4,y5,y6,y7,y8"
SEED=202612292312
def input_bytes(p):
    if p.suffix==".zip":
        with zipfile.ZipFile(p) as z:
            info=z.getinfo("airfoil_self_noise.dat")
            if info.file_size!=59984:raise ValueError(info.file_size)
            return z.read(info)
    return p.read_bytes()


def anonymous_key(k):
    c,a,v,h=k
    return tuple(x/y for x,y in zip((v,h,c,a),map(D,("46.1","0.00407","0.11","11.3"))))


def group(data):
    if sha256(data).hexdigest()!=INPUT_DIGEST:raise ValueError("input changed")
    records=defaultdict(dict)
    for row in data.decode('ascii').splitlines():
        if row.strip():
            f,a,c,v,h,y=map(D,row.split())
            assert f==int(f)
            key=(c,a,v,h)
            assert f not in records[key]
            records[key][int(f)]=y
    assert len(records)==106 and sum(map(len,records.values()))==1503
    eligible=sorted(k for k,v in records.items() if all(f in v for f in GRID))
    assert len(eligible)==93
    return records,eligible


def partition(eligible):
    parts={a:[] for a in ("train","v1","v2","A","B","C")}
    others=defaultdict(list)
    for k in eligible:
        if k[0]==D("0.0254"):
            parts["C" if k[2]==D("71.3") else "A"].append(k)
        elif k[2]==D("71.3"):parts["B"].append(k)
        else:others[k[0]].append(k)
    rng=random.Random(SEED)
    for c,group in sorted(others.items()):
        rng.shuffle(group)
        n=2 if c==D(".1524") else 1
        parts["v1"]+=group[:n]
        parts["v2"]+=group[n:2*n]
        parts["train"]+=group[2*n:]
    for k,v in parts.items():rng.shuffle(v)
    assert list(map(len,parts.values()))==[43,6,6,10,24,4]
    assert sorted(x for v in parts.values() for x in v)==eligible
    return parts


def to_text(source,ks):
    def nums(k):
        return anonymous_key(k)+tuple((source[k][f]-120)/5 for f in GRID)
    return HEADER+"\n"+"".join(",".join(f"{v:.12f}" for v in nums(k))+"\n" for k in ks)


def create(data,folder):
    curves,ids=group(data)
    parts=partition(ids)
    folder.mkdir(parents=True,exist_ok=True)
    verify={}
    for k,v in parts.items():
        content=to_text(curves,v).encode('ascii')
        verify[k]=dict(n=len(v),sha256=sha256(content).hexdigest())
        name=folder/(k+".csv")
        if not name.exists():
            with name.open("xb") as f:f.write(content)
        assert name.read_bytes()==content
    return verify


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--source",type=Path,default=Path("airfoil_self_noise.dat"))
    parser.add_argument("--out",type=Path,default=Path("panels"))
    opt=parser.parse_args()
    src=input_bytes(opt.source)
    print(json.dumps(create(src,opt.out),indent=1))
