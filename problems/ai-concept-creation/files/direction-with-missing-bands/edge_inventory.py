"""Recover only training and development settings. Exclude all other records before converting levels."""
from pathlib import Path
from collections import Counter
import hashlib,sys,json
from decimal import Decimal as D
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
GRID=(800,1000,1250,1600,2000,2500,3150,4000)
def key(c,a,v,h):
    return tuple(f"{z/k:.12f}" for z,k in zip((v,h,c,a),map(D,("46.1","0.00407","0.11","11.3"))))
def raw(allow=False):
    lines=[]
    for k in ("train","v1","v2"):
        p=Path("panels",k+".csv")
        assert E.digest(p.read_bytes())==E.read("panels.json")[k]["sha256"]
        lines.extend([tuple(t.split(",")[:4]) for t in p.read_text().splitlines()[1:]])
    assert len(lines)==len(set(lines))==55
    ix={s:i for i,s in enumerate(lines)}
    out=[{} for row in lines]
    s=Path("airfoil_self_noise.dat").read_bytes()
    assert E.digest(s)=="74c75fd71783f1e6b71f8a622b993dc592897a97cd689c5090a07147a1b097b3"
    for line in s.decode("ascii").splitlines():
        if not line.strip():continue
        entry=line.split()
        f,a,c,v,h=map(D,entry[:5])
        if c==D(".0254") or v==D("71.3"):continue
        k=key(c,a,v,h)
        if k not in ix:continue
        loc=ix[k]
        assert f not in out[loc]
        out[loc][int(f)]=float((D(entry[5])-120)/5) if allow else None
    assert all(set(GRID).issubset(d) for d in out)
    return out
def triples():
    a=E.training(3)
    pairs=[]
    for k in np.unique(a[:,2:4],axis=0):
        r=np.flatnonzero((a[:,2:4]==k).all(1))
        if len(r)==3:pairs.append(r[np.argsort(a[r,0])])
    return np.array(pairs)
def inventory():
    rows=raw(False)
    allgroups=triples()
    by_f=Counter(f for r in rows for f in r)
    print(sorted(by_f.items()))
    for k in sorted(by_f):
        if k in GRID:continue
        sel=[all(k in rows[i] for i in g[:2]) for g in allgroups]
        print(k,"source pairs",sum(sel),"triples",sum(all(k in rows[i] for i in g) for g in allgroups))
    print("edges both",[sum(all(k in rows[i] for i in g[:j] for k in (630,5000)) for g in allgroups) for j in (1,2,3)])
if __name__=="__main__":inventory()
