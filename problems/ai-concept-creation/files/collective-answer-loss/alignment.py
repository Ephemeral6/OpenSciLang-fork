"""The observation ignored by all twelve answers. No science or safety application.
Run 'python alignment.py dev', 'python alignment.py D', or 'python alignment.py U live'."""
from pathlib import Path
from fractions import Fraction
import json, csv, sys
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from trial import build,starts,load,STAGES
from build import stamp

# Numerator coefficients against P, Q, S, T, then positive divisor.
a=(1,1,0,0,2)
b=(1,-1,0,0,1)
c=(0,0,1,1,1600*np.pi)
d=(0,0,1,-1,1)
key={"Z1":(a,d),"Z2":(c,b),"Z3":(b,c),"Z4":(b,(0,0,1,1,2)),
     "Z5":(a,d),"Z6":((1,0,0,0,1),(0,0,0,1,800*np.pi))}
columns={z+"_"+k:v for z,pair in key.items() for k,v in zip(("q","r"),pair)}

def rank(rows):
    e={}
    for row in rows:
        v=list(map(Fraction,row))
        for j in sorted(e):
            if v[j]:
                v=[x-v[j]*w for x,w in zip(v,e[j])]
        if any(v):
            j=next(i for i,x in enumerate(v) if x)
            e[j]=[x/v[j] for x in v]
    return len(e)

def basis(y):
    return np.array([y[:,1].mean(),y[:,4].mean(),(y[:,:3]**2).sum()/15,(y[:,3:]**2).sum()/15])

def corr(x,y):
    a=x-x.mean()
    b=y-y.mean()
    s,t=np.linalg.norm(a),np.linalg.norm(b)
    if min(s,t)<1e-10:
        return 0.,1
    return float(a@b/(s*t)),0

def measurement(y):
    x,v=np.diff(y[:,1]),np.diff(y[:,4])
    a,zero=corr(x,v)
    b,_=corr(x,-v[::-1])
    left,_=corr(x[1:],v[:-1])
    right,_=corr(x[:-1],v[1:])
    return {"zero":zero,"C0":a,"CR":b,"J":(a-b)/2,"lag1":left,"lag2":right}

def summary(rows):
    if not rows:return {"n":0}
    v={k:np.asarray([r[k] for r in rows]) for k in rows[0] if k not in ("start","section","utc")}
    J=v["J"]
    md={k:float(v[k].mean()) for k in ("C0","CR","J","lag1","lag2")}
    lag=.5*(md["lag1"]+md["lag2"])
    return dict(n=len(J),zero=int(v["zero"].sum()),**md,lag=lag,positive=float((J>0).mean()),
                absJ=float(abs(J).mean()),rmsJ=float((J@J/len(J))**.5),
                check=bool(md["J"]>.05 and md["C0"]>lag) if len(J)>=12 else None)

def run(stage,suffix=None):
    assert stage in ("dev","D","U") and (stage=="U")==bool(suffix)
    x=build(suffix)
    groups=({f"day{j+1}":(j*1440,(j+1)*1440) for j in range(5)} | {"v1":STAGES[1],"v2":STAGES[2]}
            if stage=="dev" else {stage:STAGES[stage]})
    old={name:load(name,"measure") for name in columns}
    stats={}
    out=[]
    err=np.zeros(4)
    full=[]
    for name,(lo,hi) in groups.items():
        rows=[]
        for i in starts(x,lo,hi):
            y=x[i:i+15,:6].copy()
            z=y.copy()
            z[:,3:]=y[::-1,3:]
            r=measurement(y)
            rev=measurement(z)
            target=np.array([(basis(y)@np.asarray(v[:4]))/v[4] for v in columns.values()])
            ans=np.array([f(y) for f in old.values()])
            other=np.array([f(z) for f in old.values()])
            err=np.maximum(err,[max(abs(target-ans)),max(abs(ans-other)),abs(r["J"]+rev["J"]),
                                abs(r["C0"]-rev["CR"])])
            full.append(ans)
            rows.append(dict(section=name,start=i,utc=stamp(i),**r))
        stats[name]=summary(rows)
        out+=rows
    assert max(err)<1.e-8
    ranks={key or "all":rank([v[:4] for name,v in columns.items() if name.endswith(key)]) for key in ("q","r","")}
    classes={}
    for name,v in columns.items():
        classes.setdefault(str(v[:4]),[]).append(name)
    res=dict(stage=stage,ranks=ranks,classes=list(classes.values()),
             checks={"decomposition":float(err[0]),"invariance":float(err[1]),"antisymmetry":float(err[2]),"reverse":float(err[3])},
             old_checks=len(columns)*len(full),sections=stats,aggregate=summary(out))
    if stage=="dev":
        train=np.array(full)[:465]
        assert len([r for r in out if r["start"]<7200])==465
        z=(train-train.mean(0))/train.std(0)
        res["singular_values"]=np.linalg.svd(z,compute_uv=False).tolist()
        res["pair_correlation"]=[float((z[:,i]@z[:,i+1])/len(z)) for i in range(0,12,2)]
    if out:
        with open("order-"+stage+".csv","w",encoding="ascii",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(out[0]))
            writer.writeheader()
            writer.writerows(out)
    Path("order-"+stage+".json").write_text(json.dumps(res,allow_nan=False,indent=1)+"\n",encoding="ascii")
    print(res["ranks"],res["classes"],res["checks"])
    for name,record in stats.items():
        print(name,record.get("n"),*[round(record.get(k,0.),5) for k in ("J","C0","CR","lag","absJ","rmsJ","positive")])
    return res

if __name__=="__main__":run(*sys.argv[1:])
