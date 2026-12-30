"""Separate audit of the saved matched curves, scales, real labels and headline comparisons.
Only run after all participants have finished. Inspect original programs first."""
from pathlib import Path
import csv,json,sys
import numpy as np
import experiment as E

def data(name):return json.loads(Path(name).read_bytes())

def checks():
    result=data("unseen.json")
    assert len(data("exchanges.json"))==30
    t=np.log(np.asarray([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857]))
    basis=np.column_stack([np.ones(8),t,E.measure("R1",np.eye(8)),E.measure("R4",np.eye(8))])
    null=np.linalg.qr(basis,mode="complete")[0][:,4:]
    assert np.linalg.norm(null.T@basis)<1.e-10
    groups=data("random.json")["groups"]
    ids={a:[tag for tag,d in groups.items() if d["arm"]==a] for a in "FGT"}
    assert ids==result["instruments"]
    scales={t:float(E.measure(t,E.panel("train")[:,4:]).std()) for t in list(groups)+list(E.ORIGINS)}
    stored={}
    with Path("matched.csv").open(encoding="ascii") as h:
        for row in csv.DictReader(h):
            k=row["site"],row["author"],row["known"],row["detail"]
            y=[float(row["y"+str(j)]) for j in range(1,9)]
            assert int(row["index"])==len(stored.setdefault(k,[]))
            stored[k].append(y)
    assert len(stored)==3*6*2*9
    residual={"measure":0.,"hidden":0.,"loss":0.,"contrast":0.}
    detail={}
    rows=0
    scores=0
    valid=[t for t in groups if scales[t]>1.e-6]
    train=np.vstack((E.panel("train"),E.panel("v1"),E.panel("v2")))
    best=result["ordinary"]
    raw=data("random.json")["groups"]
    for section in ("A","B","C"):
        table=E.panel(section)
        x,y=table[:,:4],table[:,4:]
        q={t:E.measure(t,y) for t in valid}
        routine=E.baselines(train,x)[best]
        originals={t:E.predict(t,1,train,x)[0] for t in E.ORIGINS}
        newer={t:E.predict(t,3,train,x) for t in E.ORIGINS}
        for author in reversed(E.ORIGINS):
            record=author,section
            src={"early":originals[author],"late":newer[author][0],"deleted":newer[author][1],
                 "R5":newer["R5"][0],"R6":newer["R6"][0],"zero":np.zeros_like(y),
                 "original43":E.predict(author,1,E.panel("train"),x)[0],
                 "ordinary":routine,"mean":np.tile(train[:,4:].mean(0),(len(y),1))}
            for anchor in ("early","late"):
                known={t:E.measure(t,src[anchor]) for t in E.ORIGINS}
                for label,donor in src.items():
                    z=np.array(stored[section,author,anchor,label])
                    assert z.shape==y.shape
                    rows+=len(z)
                    for t in E.ORIGINS:
                        delta=abs(E.measure(t,z)-known[t])/scales[t]
                        residual["measure"]=max(residual["measure"],float(max(delta)))
                    residual["hidden"]=max(residual["hidden"],float(np.max(abs((z-donor)@null))))
                    entry={}
                    for t in valid:
                        err=E.measure(t,z)-q[t]
                        mse=float((err@err)/(len(err)*scales[t]**2))
                        reported=result["tests"][section][author][anchor][label][t]
                        residual["loss"]=max(residual["loss"],abs(mse-reported))
                        scores+=1
                        entry[t]=mse
                    detail[section,author,anchor,label]=entry
    ok=True
    stronger=True
    if len([t for t in valid if raw[t]["arm"]=="F"])<8:ok=stronger=None
    else:
        for section in ("A","B"):
            for anchor in ("early","late"):
                def vector(label):
                    return np.array([sum(detail[section,t,anchor,label][k] for k in ids["F"])/8 for t in E.ORIGINS[:4]])
                local=result["sums"]["F"]["open"][section][anchor]
                for donor,value in local["mean"].items():
                    residual["contrast"]=max(residual["contrast"],abs(float(vector(donor).mean())-value))
                a,b=vector("early"),vector("late")
                ok=bool(ok and a.sum()>0 and b.sum()<=.9*a.sum() and sum(b<a)>=3)
                for p in ("ordinary","R5","R6","deleted","mean","zero"):
                    stronger=bool(stronger and ok and vector(p).sum()>0 and b.sum()<=.9*vector(p).sum())
    assert result["clears"]==ok and result["stronger"]==stronger
    assert max(residual.values())<=1.e-8
    out=dict(n=rows,losses=scores,max_abs=residual,clears=ok,stronger=stronger)
    print(out)
    Path("verify-unseen.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")
if __name__=="__main__":checks()
