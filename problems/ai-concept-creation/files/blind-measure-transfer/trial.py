"""Evaluation of the three measurement-information conditions.
Run only after reading every submitted source. The whitelist is not a sandbox.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import ast
import math
import json
import numpy as np

SOURCE=Path("../question-before-principle")
ROOT=Path("../../../qbo-disruptions/files")
PRELOCK=Path("../blind-consequence-cost")
FILES=["qbo-singapore-layer-lead/months.csv","qbo-igra-paired-days/profiles.csv"]
EXPECTED=["564adf761849a9d87cbbf5203a97be0fc1c19d88bf4b6baa762bb8ae1b9f995f",
          "de02865edf138f9d6e9b96bfeb210a39a5897564740dee1c21e75de45254d293"]
TAGS=["S"+str(i) for i in range(1,7)]


def load(p):
    return json.loads(Path(p).read_bytes())


def sha(b):
    return sha256(b).hexdigest()


def data(root,which):
    raw=(root/FILES[which]).read_bytes()
    assert sha(raw)==EXPECTED[which]
    records=list(csv.DictReader(raw.decode("utf-8-sig").splitlines()))
    levels=["50","45","40","35","30"]
    if which:
        records=[r for r in records if r["site"]=="MYM00096413"]
        x=[[float(r["u"+s]) if r["u"+s] else np.nan for s in levels] for r in records]
    else:
        x=[[int(r["U"+s+"_10"])/10 for s in levels] for r in records]
    assert len(x)==432 and all(r["month"]==f"{1990+i//12}-{1+i%12:02}" for i,r in enumerate(records))
    return np.array(x)


def target(f):
    a=f[:,0]
    return float((a-np.minimum.accumulate(a)).mean())


def supplied(train):
    raw="".join(",".join(f"{v:.1f}" for v in row)+"\n" for row in train)
    lines=["t,y"]
    for i in range(12,235):
        a=[round(v*10) for v in train[i:i+6,0]]
        y=sum(v-min(a[:j+1]) for j,v in enumerate(a))/60
        lines.append(f"{i},{y:.12f}")
    labelled="\n".join(lines)+"\n"
    digest=load("allocation.json")["sha256"]
    assert sha(raw.encode())==digest["data.csv"]
    assert sha(labelled.encode())==digest["labels.csv"]
    return np.array([float(line.split(",")[1]) for line in lines[1:]])


def fixed(x):
    v=x.copy()
    v.flags.writeable=False
    return v


def program(name,train,labels):
    src=Path(name).read_bytes()
    assert sha(src)==load("approved.json")[name]
    tree=ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node,ast.Import):
            assert all(a.name in ("numpy","math") for a in node.names)
        assert not isinstance(node,(ast.ImportFrom,ast.Global))
        if isinstance(node,ast.Name):
            assert node.id not in ("open","exec","compile","input","eval","globals","locals",
                   "getattr","setattr","type","__import__","vars","breakpoint","help")
        if isinstance(node,ast.Attribute):assert not node.attr.startswith("__")
    space={}
    exec(compile(tree,name,"exec"),space)
    fns=space["build"](train.copy(),labels.copy())
    assert len(fns)==5 and all(callable(v) for v in fns)
    return fns


def scalar(fn,array):
    v=float(fn(fixed(array)))
    if not np.isfinite(v):raise ValueError("nonfinite")
    return v


def windows(x,begin,end):
    for t in range(max(12,begin),end-5):
        if np.isfinite(x[t-12:t+6]).all():
            yield t,x[t-12:t],x[t:t+6]


def predict(x,begin,end,fns,full=False):
    measure,p,a,z,group=fns
    rows=[]
    for t,h,f in windows(x,begin,end):
        row=dict(i=t,y=target(f),p=scalar(p,h),a=scalar(a,h))
        if full:
            row["z"]=scalar(z,f)
            row["g"]=scalar(group,h)
            assert row["g"] in {-1,0,1}
            tests=[f,f[::-1],f+7,f*1.5,np.roll(f,1,axis=1)]
            row["err"]=[abs(scalar(measure,u)-target(u)) for u in tests]
        rows.append(row)
    return rows


def loss(r,k="p"):
    return sum((v[k]-v["y"])**2 for v in r)/len(r)


def row_kernel(train,labels,h):
    ref=train[11:234]
    d=((ref-h[-1])**2).sum(1)
    w=np.exp((d.min()-d)/(10*(.3*ref.std())**2))
    return float(w@labels/w.sum())


def feedback(name,root):
    x=data(root,0)
    train=x[:240]
    labels=supplied(train)
    fns=program(name,train,labels)
    r=predict(x,240,288,fns)
    assert len(r)==43
    for row in r:
        row["row"]=row_kernel(train,labels,x[row["i"]-12:row["i"]])
    return dict(n=len(r),prediction_MSE=loss(r),ablation_MSE=loss(r,"a"),reference_MSE=loss(r,"row"))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--root",type=Path,default=ROOT)
    a=ap.parse_args()
    print(json.dumps(feedback(a.file,a.root),allow_nan=False))
