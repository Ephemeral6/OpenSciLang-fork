"""Exchange the part of a curve the original six instruments do not determine.
See unseen-plan.zh.md. Inspect every instrument and predictor before execution.
The controls subcommand uses only original instruments and training responses."""
from pathlib import Path
import numpy as np
import sys,json
import experiment as E
import assess as A

F=np.array([0.571428571,0.714285714,0.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857])
Z=np.log(F/F[0])/np.log(F[-1]/F[0])-.5
SOURCES=("early","late","original43","deleted","ordinary","R5","R6","mean","zero")

def instruments(tags):
    return [E.get_code(tag+"_question.py")["measure"] for tag in tags]

def take(fn,a):
    v=np.array([float(fn(E.frozen(b))) for b in a])
    if not np.isfinite(v).all():raise ValueError("nonfinite reading")
    return v

def measure(fs,y):
    return np.column_stack([take(f,y) for f in fs])

class Frame:
    def __init__(self,train):
        self.old=instruments(E.ORIGINS)
        self.scale=measure(self.old,train).std(axis=0)
        assert min(self.scale)>1.e-6
        a=measure(self.old,np.eye(8))[:,[0,2]]
        c=np.column_stack((a,np.ones(8),Z))
        assert np.linalg.matrix_rank(c)==4
        assert np.max(abs(a.T@c[:,2:]))<1.e-11
        self.lift=np.linalg.solve(a.T@a,a.T)
        self.N=np.eye(8)-c@np.linalg.pinv(c)
        self.max_old=np.zeros(6)
        self.max_hidden=0.
        self.max_self=0.
        self.checks=0
    def combine(self,u,v):
        old=measure(self.old,u)
        y=old[:,[0,2]]@self.lift+v@self.N
        y+=(take(self.old[1],y)-old[:,1])[:,None]*Z
        y+=(old[:,4]-take(self.old[4],y))[:,None]
        self.max_old=np.maximum(self.max_old,np.max(abs(measure(self.old,y)-old)/self.scale,axis=0))
        self.max_hidden=max(self.max_hidden,float(np.max(abs((y-v)@self.N))))
        if np.array_equal(u,v):
            self.max_self=max(self.max_self,float(np.max(abs(u-y))))
        self.checks+=len(u)
        assert np.max(self.max_old)<=1e-8 and max(self.max_hidden,self.max_self)<1.e-8
        return y
    def info(self):
        return dict(checked=self.checks,old=self.max_old.tolist(),hidden=self.max_hidden,
                    identity=self.max_self,sd=self.scale.tolist(),rank=int(np.linalg.matrix_rank(self.N,tol=1.e-8)))

def controls():
    x=E.training(1)[:,4:]
    f=Frame(x)
    assert f.info()["rank"]==4
    assert np.max(abs(f.combine(x,x)-x))<1.e-9
    y=f.combine(x,x[::-1])
    assert np.max(abs(f.combine(y,x)-x))<1.e-9
    assert np.max(abs((y-x)@f.N))>.1
    assert np.max(abs(take(f.old[1],x+2*Z)-take(f.old[1],x)+2))<1.e-10
    # Zero hidden shape and an added straight line must be indistinguishable after matching.
    a=f.combine(x,np.zeros_like(x))
    b=f.combine(x,3.*np.ones_like(x)+2*Z)
    assert np.max(abs(a-b))<1.e-10
    print(f.info())

def means(score,clusters):
    return float(np.mean([np.mean([score[tag] for tag in group]) for group in clusters]))

def main():
    groups=E.read("random.json")["groups"]
    assert len(groups)==24 and len(E.read("exchanges.json"))==30
    ids={a:[k for k,v in groups.items() if v["arm"]==a] for a in ("F","G","T")}
    assert all(len(lst)==8 for lst in ids.values())
    calibration={a:A.calibration(lst) for a,lst in ids.items()}
    names=[k for a in ids for k in calibration[a]["valid"]]
    readers=instruments(names)
    scale=np.array([calibration[groups[k]["arm"]]["questions"][k]["sd"] for k in names])
    frame=Frame(E.training(1)[:,4:])
    full=E.training(3)
    select=A.reference_choice()["choice"]
    results=dict(instruments=ids,ordinary=select,calibration=calibration,tests={},sums={})
    points=[]
    for site in A.SITES:
        print(site,flush=True)
        test=E.panel(site)
        x,y=test[:,:4],test[:,4:]
        measured=measure(readers,y)
        common=E.baselines(full,x)[select]
        early={k:E.predict(k,1,full,x)[0] for k in E.ORIGINS}
        late={k:E.predict(k,3,full,x) for k in E.ORIGINS}
        row={}
        for k in E.ORIGINS:
            print(site,k,flush=True)
            a,b=early[k],late[k][0]
            original=E.predict(k,1,E.training(1),x)[0]
            other=dict(early=a,late=b,original43=original,deleted=late[k][1],ordinary=common,
                       R5=late["R5"][0],R6=late["R6"][0],mean=np.tile(full[:,4:].mean(0),(len(x),1)),
                       zero=np.zeros_like(a))
            def losses(z):
                return dict(zip(names,np.mean(((measure(readers,z)-measured)/scale)**2,axis=0).tolist()))
            row[k]=dict(original={p:losses(z) for p,z in (("early",a),("late",b),("original43",original))})
            for anchor in ("early","late"):
                block={}
                for source,z in other.items():
                    matched=frame.combine(other[anchor],z)
                    block[source]=losses(matched)
                    for j,yhat in enumerate(matched):
                        points.append([site,k,anchor,source,j,*yhat.tolist()])
                row[k][anchor]=block
        results["tests"][site]=row
    results["checks"]=frame.info()
    for arm,info in calibration.items():
        for reduced in (False,True):
            taskset=info["clusters"] if reduced else [[k] for k in info["valid"]]
            if not taskset:continue
            label=arm+("_cluster" if reduced else "")
            results["sums"][label]={}
            for setname,subjects in (("open",E.ORIGINS[:4]),("routine",E.ORIGINS[4:])):
                tests={}
                for site in A.SITES:
                    tests[site]={}
                    for anchor in ("early","late"):
                        score={s:np.array([means(results["tests"][site][k][anchor][s],taskset) for k in subjects])
                               for s in SOURCES}
                        avg={s:float(v.mean()) for s,v in score.items()}
                        win=int(np.sum(score["late"]<score["early"]))
                        better=avg["early"]>0 and avg["late"]<=.90*avg["early"] and win>=3
                        control=min(avg[s] for s in ("deleted","ordinary","R5","R6","mean","zero"))
                        tests[site][anchor]=dict(mean=avg,wins=win,
                               per_author={s:v.tolist() for s,v in score.items()},
                               gain=1-avg["late"]/avg["early"] if avg["early"]>0 else None,
                               clears=bool(better) if setname=="open" else None,
                               stronger=bool(better and control>0 and avg["late"]<=.90*control) if setname=="open" else None)
                results["sums"][label][setname]=tests
    results["complete"]=len(calibration["F"]["valid"])==8
    for field in ("clears","stronger"):
        results[field]=(all(results["sums"]["F"]["open"][site][anchor][field]
                            for site in ("A","B") for anchor in ("early","late")) if results["complete"] else None)
    print("Checks",results["checks"],results["clears"],results["stronger"])
    Path("unseen.json").write_text(json.dumps(results,separators=(",",":"),allow_nan=False),encoding="ascii")
    import csv
    with Path("matched.csv").open("w",encoding="ascii",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["site","author","known","detail","index"]+[f"y{i}" for i in range(1,9)])
        writer.writerows(points)

if __name__=="__main__":
    if sys.argv[1]=="controls":controls()
    elif sys.argv[1]=="students":main()
    else:raise ValueError("controls or students")
