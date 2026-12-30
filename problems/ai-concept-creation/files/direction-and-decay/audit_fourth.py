"""Check new fourth-setting consequences after all submissions finish.
Independent grouping, orientation determinants and centered pairwise error identities."""
from pathlib import Path
import math,sys,json,itertools
import numpy as np
import experiment as E
def rate(d):
    y=d[:,4:]
    z=y-y.mean(axis=1,keepdims=True)
    return (np.diff(z,axis=0).T/np.diff(np.log(d[:,0]))).T
def direct(a,b,lag):
    # Oriented areas in a collection of 2x2 blocks.
    s=0.
    for j in range(len(a)-lag):
        s+=np.linalg.det([[a[j],a[j+lag]],[b[j],b[j+lag]]])
    return s
def measure(p,q,lag=1):
    return np.array([direct(u,v,lag) for u,v in zip(p,q,strict=True)])
def score(p,q):
    mats=[]
    for row,target in zip(p,q):
        v=[]
        for j in (-1,0,1):
            diff=[row[i+j]-target[i] for i in range(1,7)]
            v.append(math.fsum((a-b)**2 for a,b in itertools.combinations(diff,2))/36.)
        mats.append(v)
    return np.sqrt(np.mean(mats,axis=0))
def main():
    d=E.read("directions-fourth.json")
    t=E.training(3)
    b=E.panel("B")
    pairs={}
    for row in b:
        key=tuple(row[2:4])
        v=[z for z in t if tuple(z[2:4])==key]
        if len(v)==3:
            mat=np.array(sorted(v+[row],key=lambda z:z[0]))
            pairs[key]=rate(mat)
    assert len(pairs)==14
    keys=sorted(pairs)
    assert np.allclose(keys,d["labels"])
    U,V,W=np.array([pairs[key] for key in keys]).transpose(1,0,2)
    gaps=[]
    def verify(a,c):
        gap=float(abs(np.asarray(a)-np.asarray(c)).max())
        assert gap<1.e-9,gap
        gaps.append(gap)
    result={}
    forward=reverse=useful=True
    for name,x,y in (("UV",U,V),("VW",V,W),("UW",U,W)):
        r=d[name]
        e=score(x,y)
        verify(e,r["shift"]["rmse"])
        if name!="UV":useful&=bool(e[0]<=min(e[1],e[2])*.9)
        item={"errors":e.tolist()}
        for label,p,q in [("original",x,y),("common_removed",x-x.mean(0),y-y.mean(0))]:
            a=measure(p,q)
            v=a/(np.sqrt((p*p).sum(1))*np.sqrt((q*q).sum(1)))
            verify(a,r[label]["values"])
            verify(v,r[label]["normalized"])
            verify(a.sum(),r[label]["total"])
            verify(np.sum(a>0),r[label]["positive"])
            for k in (2,3):verify(measure(p,q,k),r["other_lags"][str(k)][int(label!="original")]["values"])
            if name=="UW":
                forward&=bool(np.sum(a>0)>=10 and sum(a)>0)
                reverse&=bool(np.sum(a<0)>=10 and sum(a)<0)
            item[label]=dict(positive=int(sum(a>0)),total=float(a.sum()))
        result[name]=item
        for j,key in enumerate(keys):
            take=np.arange(14)!=j
            v=measure(x[take]-x[take].mean(0),y[take]-y[take].mean(0))
            verify([np.sum(v>0),np.sum(v<0),len(v),v.sum()],r["drop_one"][j]["common_removed"][:4])
    flags=dict(forward=forward,backward=reverse,useful=useful)
    assert flags==d["primary"]
    result.update(primary=flags,checks=len(gaps),max_error=max(gaps))
    text=(json.dumps(result,allow_nan=False,indent=1)+"\n").encode("ascii")
    out=Path("audit-fourth.json")
    if not out.exists():
        with out.open("xb") as h:h.write(text)
    assert out.read_bytes()==text
    print(result)
if __name__=="__main__":main()
