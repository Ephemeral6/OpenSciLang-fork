"""Independent scores and known-answer controls, from released historical tables.
Does not re-run model inference services. Read all archived Python before use.
"""
from pathlib import Path
import argparse
import numpy as np
import hashlib
import csv
from collections import Counter
from audit import load,program
from settle import outcomes


def parse(root):
    def table(p):
        with (root/p).open(encoding="utf-8-sig",newline="") as f:
            return list(csv.DictReader(f))
    a=table("qbo-singapore-layer-lead/months.csv")
    b=table("qbo-igra-paired-days/profiles.csv")
    b=[r for r in b if r["site"]=="MYM00096413"]
    assert [v["month"] for v in a]==[v["month"] for v in b]
    return np.asarray([[int(row["U"+s+"_10"])*.1 for s in ("50","45","40","35","30")]
                       for row in a]).round(1),np.asarray([[float(v) if v else np.nan for v in
                       [row[k] for k in ("u50","u45","u40","u35","u30")]] for row in b])


def target(name,yy):
    if name=="P2":
        return max(v-yy[j] for i,v in enumerate(yy) for j in range(i+1))
    if name=="P4":
        return sum(yy)/6
    z=0.
    total=0.
    for i in range(1,len(yy)):
        z=max(0.,z+yy[i]-yy[i-1])
        total+=z
    return total/6


def table(data,fst,lst,key):
    t,h,f=[],[],[]
    for i in range(fst,lst-5):
        a=data[i-12:i+6]
        if np.isfinite(a).all():
            t.append(i)
            h.append(a[:12])
            f.append(a[12:])
    y=[target(key,v[:,0]) for v in f]
    return np.array(t),np.array(h),np.array(f),np.array(y)


def check_quality(key,cal,test,record,log,functions):
    _,x,_,y=cal
    ii,xx,ff,yy=test
    p,q,w,b=functions
    assert [z["i"] for z in log]==ii.tolist()
    def close(a,c):
        assert np.allclose(a,c,atol=1e-8,rtol=1e-8),key
    close(yy,[z["y"] for z in log])
    # Reverse the call order and check both prediction and target evaluation.
    for field,data,fun in (("p",xx,w),("a",xx,b),("g",xx,q),("y",ff,p)):
        pred=[float(fun(z.copy())) for z in data[::-1]]
        close(pred[::-1],[r[field] for r in log])
    def examine(name,values):
        loss=sum((v-a)**2 for v,a in zip(values,yy,strict=True))/len(yy)
        close(loss,record["all_mse"][name])
        if record["baseline"]==name:
            close(values,[r["b"] for r in log])
    examine("recent",[target(key,h[-6:,0]) for h in xx])
    examine("mean",[sum(y)/len(y)]*len(yy))
    x=x.reshape(len(x),60)
    xx=xx.reshape(len(xx),60)
    s=x.std(axis=0)
    u=(x-x.mean(axis=0))/s
    v=(xx-x.mean(axis=0))/s
    # SVD, not the normal equations used by the scorer.
    a,d,vt=np.linalg.svd(u,full_matrices=False)
    for lam in [.1,1,10,100,1000]:
        co=vt.T@((d/(d**2+lam))*(a.T@(y-y.mean())))
        examine("ridge_"+str(lam),v@co+y.mean())
    norms=np.sum(u**2,axis=1)[None,:]+np.sum(v**2,axis=1)[:,None]-2*v@u.T
    ranked=np.argsort(norms,axis=1,kind="stable")
    for n in [5,15,40]:
        examine("nn_"+str(n),np.array([sum(y[idx[:n]])/n for idx in ranked]))
    for col in "pabo":
        close(np.mean([(z[col]-z["y"])**2 for z in log]),record["mse"][col])
    delta=(np.mean([z["y"] for z in log if z["g"]==1])-
           np.mean([z["y"] for z in log if z["g"]==-1]))/y.std() if record["delta_sd"] is not None else None
    if delta is not None:
        close(record["delta_sd"],delta)
    counts=Counter(z["g"] for z in log)
    m=record["mse"]
    yes=(counts[1]>=6 and counts[-1]>=6 and delta>=.5 and
         m["p"]<=.95*m["b"] and m["p"]<=.95*m["a"])
    assert bool(yes)==record["passed"]


def main(root,file):
    kit,igra=parse(root)
    ref=load(file)
    count=0
    for name,trial in ref["trials"].items():
        key=name.split("_")[0]
        functions=program(name+".py",kit[:240])
        dev=table(kit,12,240,key)
        for id,source,start,end in (("Dev",kit,240,288),("A",kit,288,432),("B",igra,288,432)):
            ev=table(source,start,end,key)
            assert len(ev[0])=={"Dev":43,"A":139,"B":80}[id]
            check_quality(key,dev,ev,trial["summary"][id],trial["trace"][id],functions)
            count+=len(ev[0])
    assert len(ref["trials"])==16
    assert outcomes([0.,6.,6.,6.,6.,6.])["average_recovery"]==5.
    assert outcomes([6.]*6)["average_recovery"]==0.
    print("Independent targets, reverse calls, baseline predictions and counts agree for",count,"windows.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    p.add_argument("--file",type=Path,default=Path("results.json"))
    opt=p.parse_args()
    main(opt.root,opt.file)
