"""Independent outcome and loss checks on a released scoring run.
Reverse the function calls, reconstruct targets by recurrence, and
check every participant comparison from the individual predictions.
"""
import argparse
from pathlib import Path
import numpy as np
from statistics import mean
from itertools import combinations
import csv
import json
import trial as T


def close(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:close(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for v,u in zip(a,b):close(v,u)
    elif isinstance(a,(int,float)):
        assert np.isclose(a,b,rtol=1.e-8,atol=1.e-8),(a,b)
    else:assert a==b


def independent(f):
    v=0.
    total=0.
    for d in np.diff(f[:,0]):
        v=max(0.,v+d)
        total+=v
    return total/6


def baseline(train,y,x):
    # Normalized ridge by SVD, direct average by scalar distance.
    hist=np.stack([train[t-12:t] for t in range(12,235)])
    tr=hist.reshape(len(y),-1)
    ctr,sc=tr.mean(0),tr.std(0)
    u,d,v=np.linalg.svd((tr-ctr)/sc,full_matrices=False)
    beta=v.T@((u.T@(y-y.mean()))*d/(d*d+10.))
    ridge=(x.reshape(len(x),-1)-ctr)/sc@beta+y.mean()
    ref=hist[:,-1]
    denom=2*5*(.30*ref.std())**2
    dist=np.sum((ref[None]-x[:,-1,None,:])**2,axis=2)
    weights=np.exp(-dist/denom)
    row=np.average(np.tile(y,(len(x),1)),axis=1,weights=weights)
    return ridge,row


def mean_losses(log):
    return sum((r["p"]-r["y"])**2 for r in log)/len(log)


def verify(file,source,root,compare=None):
    result=T.load(file)
    if compare is not None:close(result,T.load(compare))
    a,b=T.data(root,0),T.data(root,1)
    c=np.concatenate([a,np.genfromtxt(source/"next_input.csv",delimiter=",")])
    train=a[:240]
    labels=T.supplied(train)
    truth=np.array([independent(train[i:i+6]) for i in range(12,235)])
    close(truth.tolist(),labels.tolist())
    task=dict(Dev=(a,240,288),A=(a,288,432),B=(b,288,432),C=(c,432,443))
    count=0
    for site,(x,i,j) in task.items():
        ids=[t for t in range(i,j-5) if np.isfinite(x[t-12:t+6]).all()]
        assert ids==[v["i"] for v in result["reference"][site]["trace"]]
        h=np.stack([x[t-12:t] for t in ids])
        f=np.stack([x[t:t+6] for t in ids])
        r,o=baseline(train,truth,h)
        close(r.tolist(),[v["ridge"] for v in result["reference"][site]["trace"]])
        close(o.tolist(),[v["row"] for v in result["reference"][site]["trace"]])
        y=np.array([independent(m) for m in f])
        base=min(np.mean((o-y)**2),np.mean((r-y)**2))
        for stage in ("first","final"):
            m={}
            for who,arm in sorted(result["arms"].items()):
                key=who+"_"+stage
                run=result["trials"][key]
                z=run["sites"][site]
                log=z["trace"]
                assert ids==[u["i"] for u in log]
                close(y.tolist(),[u["y"] for u in log])
                funcs=T.program(key+".py",train,labels)
                for col,fn,values in [("p",funcs[1],h),("a",funcs[2],h),("g",funcs[4],h),("z",funcs[3],f)]:
                    computed=[float(fn(u.copy())) for u in values[::-1]][::-1]
                    assert np.allclose(computed,[u[col] for u in log],rtol=1.e-8,atol=1.e-8)
                for u,report in zip(f,log,strict=True):
                    tests=[u,np.flipud(u),7+u,u*1.5,u[:,[4,0,1,2,3]]]
                    delta=[abs(float(funcs[0](v.copy()))-independent(v)) for v in tests]
                    assert np.allclose(delta,report["err"],atol=1.e-8)
                count+=len(ids)
                q=np.array([u["p"] for u in log])
                actual=float(np.mean((q-y)**2))
                close(actual,z["mse"])
                m.setdefault(arm,[]).append(actual)
                values=np.array([funcs[3](train[t:t+6].copy()) for t in range(12,235)])
                sd=float(values.std())
                design=np.column_stack((np.ones(len(truth)),truth))
                coef=np.linalg.lstsq(design,values,rcond=None)[0]
                ratio=float((values-design@coef).std()/sd) if sd else 0.
                pos=[u["z"] for u in log if u["g"]==1]
                neg=[u["z"] for u in log if u["g"]==-1]
                if sd==0 or ratio<=1.e-6:status="degenerate"
                elif len(pos)<5 or len(neg)<5:status="unresolved"
                else:status="passes" if mean(pos)-mean(neg)>=sd*.5 else "fails"
                assert status==z["auxiliary"]["status"]
                close(ratio,run["nonlinear_fraction"])
            ref=result["comparisons"][stage][site]
            for k,rates in ref["contrasts"].items():
                first,second=k.split("_vs_")
                low,high=m[first],m[second]
                close(1-mean(low)/mean(high),rates["relative"])
                close(1-mean(low)/base,rates["over_best"])
                paired=[1-i/j for i,j in zip(low,high)]
                close(paired,rates["paired"])
                assert bool(mean(low)<=.9*mean(high) and mean(low)<=.95*base and min(paired)>0)==rates["clears"]
    assert count==3216
    print("Independently checked",count,"program windows, five measurement tests each, comparisons and side outcomes.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("file",type=Path)
    p.add_argument("--source",type=Path,default=T.SOURCE)
    p.add_argument("--root",type=Path,default=T.ROOT)
    p.add_argument("--compare",type=Path)
    args=p.parse_args()
    verify(args.file,args.source,args.root,args.compare)
