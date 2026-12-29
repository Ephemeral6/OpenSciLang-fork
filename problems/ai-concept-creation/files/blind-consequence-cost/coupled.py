"""Retrospective perturbations on monthly measurements, not independent labels.
Keeps the forecast columns fixed. Recomputes every outcome on a common timeline.
Requires NumPy. All optimization costs are integral.
"""
import argparse
import csv
import json
from pathlib import Path
from decimal import Decimal
from hashlib import sha256
from itertools import product, combinations
import numpy as np
from bound import panel,DEFAULT,order

ROOT=Path("../../../qbo-disruptions/files")
LEVEL=100000000
FILES=["qbo-singapore-layer-lead/months.csv","qbo-igra-paired-days/profiles.csv"]
HASHES=["564adf761849a9d87cbbf5203a97be0fc1c19d88bf4b6baa762bb8ae1b9f995f",
        "de02865edf138f9d6e9b96bfeb210a39a5897564740dee1c21e75de45254d293"]


def values(root,site):
    b=int(site=="B")
    raw=(root/FILES[b]).read_bytes()
    assert sha256(raw).hexdigest()==HASHES[b]
    tab=list(csv.DictReader(raw.decode("utf-8-sig").splitlines()))
    if b:
        tab=[row for row in tab if row["site"]=="MYM00096413"]
    assert len(tab)==432
    def single(r):
        if not b:return int(r["U50_10"])*10000000
        if not r["u50"]:return None
        v=Decimal(r["u50"])*LEVEL
        assert int(v)==v
        return int(v)
    return [single(r) for r in tab[288:]]


def recovery(x):
    # 1e-8 units divided by six, converted into 1e-6 units by round-to-even.
    s=(x-np.minimum.accumulate(x,axis=-1)).sum(axis=-1)
    q,r=np.divmod(s,600)
    return q+((r>300)|((r==300)&(q%2==1)))


def optimize(table,positions,labels,pred,delta,selected):
    # Last five trits are the state. Middle trit 1 means zero displacement.
    # When a month is locked we collapse all three options to its actual value.
    # This allows all 729 transitions without sentinels for inaccessible states.
    choices=np.array(list(product(range(3),repeat=6)),dtype=int)
    x=np.array([0 if v is None else v for v in table],dtype=np.int64)
    known=np.array([v is not None for v in table])
    series=np.clip(x[:,None]+np.array([-delta,0,delta],dtype=np.int64),
                   x[known].min(),x[known].max())
    series[~known,:]=0
    jmap={v-288:i for i,v in enumerate(positions)}
    usable=set(i+k for i in jmap for k in range(6))
    assert all(known[i] for i in usable)
    for j,i in jmap.items():
        assert abs(int(recovery(x[j:j+6]))-labels[i])<=1
    names=list(combinations(pred,2))
    count=len(names)
    locked=np.zeros((count,len(x)),dtype=bool)
    for k,(a,b) in enumerate(names):
        for t in selected[a+"/"+b]:
            locked[k,t-288:t-282]=True
    f=np.array([pred[k] for k,l in names],dtype=np.int64)
    g=np.array([pred[l] for k,l in names],dtype=np.int64)
    y=np.asarray(labels,dtype=np.int64)
    gaps=np.abs(g-y)-np.abs(f-y)
    side=np.sign(gaps.sum(axis=1))
    assert (side!=0).all()
    states=np.zeros((count,243),dtype=np.int64)
    prev=[]
    # Reset the tiny rounding discrepancy at the zero perturbation by working
    # from raw measurements throughout, and explicitly check the original ranks.
    original=np.array([int(recovery(x[t-288:t-282])) for t in positions])
    init=side*(np.abs(g-original)-np.abs(f-original)).sum(axis=1)
    assert (init>0).all()
    for t in range(5,len(x)):
        if t-5 in jmap:
            col=jmap[t-5]
            window=series[np.arange(t-5,t+1),choices]
            # Precompute one outcome vector for every restriction pattern in use.
            bits=locked[:,t-5:t+1]
            masks,indices=np.unique(bits,axis=0,return_inverse=True)
            options=np.stack([recovery(np.where(m,x[t-5:t+1],window)) for m in masks])
            values_for_pairs=options[indices.reshape(-1)]
            stage=side[:,None]*(np.abs(g[:,col,None]-values_for_pairs)-
                                   np.abs(f[:,col,None]-values_for_pairs))
        else:
            stage=0
        paths=(np.repeat(states,3,axis=1)+stage).reshape(count,3,243)
        prev.append(paths.argmin(axis=1).astype(np.int8))
        states=paths.min(axis=1)
    output={}
    for k,(a,b) in enumerate(names):
        at=int(states[k].argmin())
        best=int(states[k,at])
        digits=[0]*len(x)
        for t in range(len(x)-1,4,-1):
            digits[t]=at%3
            at=int(prev[t-5][k,at])*81+at//3
        for t in range(4,-1,-1):
            digits[t]=at%3
            at//=3
        z=x.copy()
        for t,d in enumerate(digits):
            if t in usable and not locked[k,t]:z[t]=series[t,d]
        assert (z[locked[k]]==x[locked[k]]).all()
        assert max(abs(x-z))<=delta
        r=np.array([recovery(z[v-288:v-282]) for v in positions])
        assert int(side[k]*np.sum(abs(g[k]-r)-abs(f[k]-r)))==best<=init[k]
        witness={str(i+288):int(z[i]-x[i]) for i in range(len(x)) if z[i]!=x[i]}
        output[a+"/"+b]=dict(original=int(init[k]),worst=best,
                             reversed=bool(best<0),tied=bool(best==0),offsets=witness)
    return output


def test_site(path,root,site):
    t,y,p=panel(path,site)
    x=values(root,site)
    selected={a+"/"+b:[t[i] for i in order([abs(u-v) for u,v in zip(p[a],p[b])])[:6]]
              for a,b in combinations(p,2)}
    answer={"selected":selected}
    for level in (0.5,1,2,4):
        key=str(level)
        data=optimize(x,t,y,p,int(LEVEL*level),selected)
        answer[key]=data
        print(site,key,sum(b["reversed"] for b in data.values()),
              sum(b["tied"] for b in data.values()),data["H4/ROW"]["worst"],flush=True)
    return answer


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--root",type=Path,default=ROOT)
    a.add_argument("--source",type=Path,default=DEFAULT)
    a.add_argument("--out",type=Path)
    options=a.parse_args()
    obj={s:test_site(options.source,options.root,s) for s in ("A","B")}
    if options.out:
        with options.out.open("x",encoding="utf8") as f:
            json.dump(obj,f,separators=(",",":"))
