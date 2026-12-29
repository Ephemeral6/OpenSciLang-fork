"""Open-proposal pilot. Reproduce scores, not new participant sessions.
Read every program before running it. Only the exact local reviewed files
in the allowlist are loaded. The restricted interface is not a sandbox.
"""
from pathlib import Path
import argparse
import ast
import csv
import hashlib
import json
import math
import numpy as np
import os
import sys

SOURCE=("qbo-singapore-layer-lead/months.csv","qbo-igra-paired-days/profiles.csv")
DIGEST=("564adf761849a9d87cbbf5203a97be0fc1c19d88bf4b6baa762bb8ae1b9f995f",
        "de02865edf138f9d6e9b96bfeb210a39a5897564740dee1c21e75de45254d293")


def load(path):
    return json.loads(Path(path).read_bytes())


def rows(root,index):
    file=Path(root)/SOURCE[index]
    assert hashlib.sha256(file.read_bytes()).hexdigest()==DIGEST[index]
    with file.open(encoding="utf-8-sig",newline="") as f:
        data=list(csv.DictReader(f))
    levels=[50,45,40,35,30]
    if index:
        data=[r for r in data if r["site"]=="MYM00096413"]
        output=[[float(r[f"u{p}"]) if r[f"u{p}"] else np.nan for p in levels] for r in data]
    else:
        output=[[int(r[f"U{p}_10"])/10 for p in levels] for r in data]
    assert len(output)==432
    assert all(r["month"]==f"{1990+j//12:04}-{j%12+1:02}" for j,r in enumerate(data))
    return np.array(output,dtype=float)


def windows(arr,start,end):
    valid=[t for t in range(max(start,12),end-5) if np.isfinite(arr[t-12:t+6]).all()]
    assert valid
    return [(t,arr[t-12:t].copy(),arr[t:t+6].copy()) for t in valid]


def program(src,train):
    name=Path(src).name
    buf=Path(src).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==load("reviewed.json")[name]
    root=ast.parse(buf)
    for node in ast.walk(root):
        if isinstance(node,ast.Import):
            assert all(m.name in ("math","numpy") for m in node.names)
        assert not isinstance(node,(ast.ImportFrom,ast.Global))
        if isinstance(node,ast.Attribute):
            assert not node.attr.startswith("__")
        if isinstance(node,ast.Name):
            assert node.id not in ("open","exec","compile","input","eval","globals","locals",
                       "getattr","setattr","type","__import__","vars","breakpoint","help")
    space={}
    exec(compile(root,name,"exec"),space)
    return space["build"](train.copy())


def fixed(history):
    a=np.asarray(history).copy()
    a.flags.writeable=False
    return a


def scalars(fn,seq):
    y=np.array([float(fn(fixed(x))) for x in seq])
    assert np.isfinite(y).all()
    return y


def features(seq,fns):
    t,h,f=zip(*seq)
    y,g,p,a=fns
    record={"t":np.array(t),"x":np.stack(h).reshape(len(h),-1),
          "y":scalars(y,f),"g":scalars(g,h),"p":scalars(p,h),"a":scalars(a,h),
          "last":scalars(y,[v[-6:] for v in h])}
    assert set(record["g"])<={-1,0,1}
    return record


def ordinary(tr,ev):
    x=tr["x"]
    y=tr["y"]
    z=ev["x"]
    scale=x.std(axis=0)
    scale[scale==0]=1
    u=(x-x.mean(axis=0))/scale
    v=(z-x.mean(axis=0))/scale
    result={"mean":np.full(len(v),y.mean()),"recent":ev["last"]}
    m=y.mean()
    for c in (0.1,1,10,100,1000):
        coeff=np.linalg.solve(u.T@u+c*np.eye(u.shape[1]),u.T@(y-m))
        result["ridge_"+str(c)]=m+v@coeff
    dist=np.sum((u[None,:,:]-v[:,None,:])**2,axis=2)
    nn=np.argsort(dist,kind="stable",axis=1)
    for k in (5,15,40):
        result["nn_"+str(k)]=y[nn[:,:k]].mean(axis=1)
    return result


def avg(v):
    return float(np.mean(v)) if len(v) else None


def gain(a,b):
    return 1-a/b if b>0 else None


def report(r,train,ref=None,other=None):
    choices=ordinary(train,r)
    y=r["y"]
    scales=float(train["y"].std())
    base_mse={k:float(np.mean((v-y)**2)) for k,v in choices.items()}
    best=min(base_mse,key=base_mse.get)
    if ref is None:
        ref=best
    pred={"p":r["p"],"a":r["a"],"b":choices[ref],"o":choices[best]}
    errors={k:(v-y)**2 for k,v in pred.items()}
    means={k:avg(x) for k,x in errors.items()}
    up=r["g"]==1
    dn=r["g"]==-1
    def delta(x):
        return (avg(x[up])-avg(x[dn]))/scales if up.any() and dn.any() and scales>0 else None
    valid=up.sum()>=6 and dn.sum()>=6 and scales>0 and delta(y)>=.5
    gains={k:gain(means["p"],means[k]) for k in ("b","a","o")}
    passed=bool(valid and all(gains[k] is not None and gains[k]>=.05 for k in ("b","a")))
    def stress(sub):
        return gain(avg(errors["p"][sub]),avg(errors["b"][sub])) if sub.any() else None
    result=dict(n=len(y),plus=int(up.sum()),minus=int(dn.sum()),train_sd=scales,mean=avg(y),
           delta_sd=delta(y),residual_delta_sd=delta(y-pred["b"]),baseline=ref,
           hindsight=best,all_mse=base_mse,mse=means,gain=gains,passed=passed,
           phase_gain=[stress((r["t"]%6)==k) for k in range(6)],
           omit_year_gain={str(1990+j):stress((r["t"]//12)!=j) for j in sorted(set(r["t"]//12))})
    rows=[dict(i=int(t),g=int(g),y=float(v),p=float(p),a=float(a),b=float(b),o=float(o))
          for t,g,v,p,a,b,o in zip(r["t"],r["g"],y,*pred.values(),strict=True)]
    return result,rows


def score(source,root,mode="validation",teacher=None):
    kit=rows(root,0)
    training=kit[:240]
    fns=program(source,training)
    if teacher:
        y=program(teacher,training)[0]
        fns=(y,*fns[1:])
    tr=features(windows(kit,0,240),fns)
    val=features(windows(kit,240,288),fns)
    initial,trace=report(val,tr)
    results={"Dev":initial}
    traces={"Dev":trace}
    if mode=="all":
        for key,x in (("A",kit),("B",rows(root,1))):
            test=features(windows(x,288,432),fns)
            results[key],traces[key]=report(test,tr,initial["baseline"])
    return dict(summary=results,trace=traces)


if __name__=="__main__":
    opts=argparse.ArgumentParser()
    opts.add_argument("path",type=Path)
    opts.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    opts.add_argument("--all",action="store_true")
    opts.add_argument("--target",type=Path)
    opts.add_argument("--out",type=Path)
    cfg=opts.parse_args()
    data=score(cfg.path,cfg.root,"all" if cfg.all else "validation",cfg.target)
    if cfg.out:
        with cfg.out.open("x",encoding="utf8") as f:
            json.dump(data,f,separators=(",",":"),allow_nan=False)
    for title,r in data["summary"].items():
        print(title,json.dumps({k:v for k,v in r.items() if k not in ("all_mse","omit_year_gain","phase_gain")},allow_nan=False))
