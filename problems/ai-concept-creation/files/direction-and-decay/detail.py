"""Independent test of the detail hypothesis proposed in L44's final report."""
import json, itertools, math
from pathlib import Path
import numpy as np
import experiment as E

def groups():
    x=E.training(3)
    extra=E.panel("B")
    assert len(x)==55 and len(extra)==24
    cases={}
    for row in x:
        cases.setdefault(tuple(row[2:4]),[]).append(row)
    train={k:sorted(v,key=lambda r:r[0]) for k,v in cases.items() if len(v)==3}
    extend={tuple(r[2:4]):r for r in extra}
    wide={k:v+[extend[k]] for k,v in train.items() if k in extend}
    assert len(train)==15 and len(wide)==14
    return train,wide

def trend():
    x=np.log([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857])
    z=np.vander(x-x.mean(),4,increasing=True)
    q=np.linalg.qr(z)[0]
    return np.eye(8)-q@q.T

def values(rows):
    a=np.array([rows[k] for k in sorted(rows)])
    assert np.all(np.diff(a[:,:,0],axis=1)>0)
    return a[:,0,2:4],np.log(a[:,:,0]),a[:,:,4:]@trend()

def ratios(q,lo,hi):
    group,u,r=q
    slope=(r[:,lo]-r[:,hi])/(u[:,hi]-u[:,lo])[:,None]
    def one(x):
        dot=(x*slope).sum(axis=1)
        den=(x*x).sum(axis=1)
        def sub(mask):
            return float(dot[mask].sum()/den[mask].sum())
        allrows=np.ones(len(x),dtype=bool)
        q=[sub(group[:,0]!=c) for c in np.unique(group[:,0])]
        pos,neg=int((dot>0).sum()),int((dot<0).sum())
        return dict(raw=sub(allrows),clipped=float(np.clip(dot.sum()/(den.sum()+.15),0.,1.)),
             numerator=dot.tolist(),denominator=den.tolist(),positive=pos,negative=neg,
             by_chord=q,by_group=[sub(np.arange(len(x))!=j) for j in range(len(x))],
             positive_rule=pos>=10 and min(q)>0,negative_rule=neg>=10 and max(q)<0)
    return {str(k+1):one(r[:,k]) for k in range(r.shape[1])}

def check(rows,a):
    group,u,r=rows
    x=r[:,2]
    y=r[:,3]
    v=np.exp(-a*(u[:,3]-u[:,2]))[:,None]
    prediction=dict(shrink=x*v,keep=x,reverse=x/v,zero=0.*x)
    d={k:((y-z)**2).mean(axis=1) for k,z in prediction.items()}
    m={k:float(v.mean()) for k,v in d.items()}
    compare=("keep","reverse","zero")
    return dict(coefficient=a,loss=m,rows={k:v.tolist() for k,v in d.items()},
         wins={k:int((d["shrink"]<d[k]).sum()) for k in compare},
         ties={k:int((d["shrink"]==d[k]).sum()) for k in compare},
         gain={k:1-m["shrink"]/m[k] for k in compare},
         passes=all(m[k]>0 and m["shrink"]<=.9*m[k] for k in compare))

def run():
    initial,later=map(values,groups())
    old=ratios(initial,0,2)
    new=ratios(later,1,3)
    terms=old["2"]["numerator"]
    flips=sum(abs(math.fsum(x*y for x,y in zip(terms,b)))>=abs(math.fsum(terms))-1.e-12
              for b in itertools.product((-1,1),repeat=len(terms)))
    scores={k:check(later,v["clipped"]) for k,v in old.items()}
    out=dict(train=initial[0].tolist(),updated=later[0].tolist(),early=old,
             late=new,old_flips=flips,scores=scores)
    for group in (old,new):print([(j,v["raw"],v["positive"],v["clipped"]) for j,v in group.items()])
    print("training absolute tail",flips)
    print("extension",new["3"]["by_chord"],new["3"]["positive_rule"],new["3"]["negative_rule"])
    print({k:v for k,v in scores["2"].items() if k!="rows"})
    p=Path("detail.json")
    data=(json.dumps(out,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not p.exists():
        with p.open("xb") as f:f.write(data)
    assert p.read_bytes()==data
if __name__=="__main__":run()
