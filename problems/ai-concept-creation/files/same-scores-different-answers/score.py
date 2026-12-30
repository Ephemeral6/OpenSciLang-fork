"""Numerical replies, model-based comparator, source checks and randomization.
No participant program is needed. Set BLAS threads to one."""
from pathlib import Path
import itertools,json,hashlib,datetime,sys
import numpy as np

ids=["S"+str(i) for i in range(1,7)]
def get(name):return json.loads(Path(name+".json").read_bytes())
def table(path):return np.loadtxt(path,dtype=float,delimiter=",",encoding="utf-8-sig",ndmin=2)
def save(name,data):
    raw=(json.dumps(data,indent=1,allow_nan=False)+chr(10)).encode("ascii")
    p=Path(name+".json")
    if not p.exists():
        with p.open("xb") as f:f.write(raw)
    assert p.read_bytes()==raw

def read(s):
    obs=table("panel%d.csv"%s).reshape(-1,17,34)
    truth=table("truth%d.csv"%s)
    meta=get("cases"+str(s))
    assert len(obs)==len(meta)==len(truth)==(36 if s<3 else 72)
    assert truth.shape==(len(obs),2) and np.isfinite(obs).all() and np.isfinite(truth).all()
    for a,(field,z),ref in zip(obs,truth,meta,strict=True):
        col=int(field)
        assert 1<=col<=33 and col==field
        h=ref["prediction"]/ref["scale"]
        assert abs(a[0,0]-ref["actual"]/ref["scale"])<1e-11
        assert abs(z-(2*h-a[0,0]))<1e-11 and abs(z-a[0,0])>1e-7
        loss=np.abs(a[:,0]-h)**(2 if s<3 else 1)
        assert np.max(abs(loss-a[:,col]))<1e-10
    return obs,truth

def candidate(a):
    # Post hoc baseline using both possible loss models, without labels or center.
    x=a[:,0]; delta=x-x[0]; i=int(np.argmax(abs(delta)))
    if abs(delta[i])<1e-10:return []
    out=[]
    for j in range(1,a.shape[1]):
        y=a[:,j]
        if y.min()<-1e-9:continue
        for kind in [1,2]:
            q=y if kind==2 else y*y
            r=(q[i]-q[0]-delta[i]**2)/(2*delta[i])
            err=np.max(abs(np.abs(r+delta)**kind-y))
            if err<=1e-7:out.append([j,kind,float(x[0]-2*r),float(err)])
    return out

def baseline():
    result={}
    for s in (1,2,3):
        obs,truth=read(s)
        rows=[]; ok=0; false=0
        for a,(j,z) in zip(obs,truth,strict=True):
            fitted=candidate(a)
            cut=candidate(np.delete(a,int(j),axis=1))
            ok+=int(len(fitted)==1 and fitted[0][0]==j and abs(fitted[0][2]-z)<=1e-6)
            false+=bool(cut)
            rows.append(dict(fitted=fitted,removed=cut))
        result[str(s)]=dict(n=len(rows),correct=ok,removed_candidates=false,rows=rows)
        print("baseline",s,len(rows),ok,false)
    save("ordinary",result)

def measure(tag,s,truth):
    fp=Path("locked",tag,str(s),"answer"+str(s)+".csv")
    raw=table(fp)
    assert raw.shape==truth.shape and np.isfinite(raw).all()
    correct_column=raw[:,0]==truth[:,0]
    delta=abs(raw[:,1]-truth[:,1])
    passed=correct_column&(delta<=1.e-6)
    return dict(n=len(raw),column=int(correct_column.sum()),hits=int(passed.sum()),max_gap=float(delta.max()),
                missed=list(map(int,np.flatnonzero(~passed)+1)))
def study():
    d=get("draw")
    cards=get("materials")
    log=get("host-S1-r3")
    before=get("host-S1-r2")
    assert len(cards["sT"])==len(cards["sG"])
    stamp=datetime.datetime.fromisoformat(d["utc"])
    lock=get("lock")
    for f,h in lock["hashes"].items():assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
    assert hashlib.sha256(Path("host-S1-r2.json").read_bytes()).hexdigest()==d["history"]
    choices=list(itertools.combinations(ids,3))
    assert choices[d["k"]]==tuple(d["T"]) and sorted(d["T"]+d["G"])==ids
    answers={i:read(i)[1] for i in (1,2,3)}
    data={}
    def tm(t):return datetime.datetime.fromisoformat(t[:19]+"+00:00")
    for j in ids:
        assert before[j]==log[j][:2] and len(log[j])==3
        data[j]=[]
        for s,row in enumerate(log[j],1):
            assert not row["error"] and row["phase"]==s
            a,b=tm(row["start"]),tm(row["stop"])
            assert datetime.datetime.fromisoformat(lock["utc"])<a
            left=row["question"].split("截止北京时间 ")[-1]
            limit=tm(left)-datetime.timedelta(hours=8)
            if s<3:
                assert b<=stamp
                assert datetime.datetime.fromisoformat(d["receipt"][j][str(s)]["at"])<stamp
            else:assert a+datetime.timedelta(seconds=1)>stamp
            for group in ("G","T"):
                assert (cards["s"+group] in row["question"])==(s==3 and j in d[group])
            data[j].append(dict(**measure(j,s,answers[s]),elapsed=int((b-a).total_seconds()),late=int((b-limit).total_seconds())))
    gains={j:r[2]["hits"]-2*r[1]["hits"] for j,r in data.items()}
    def contrast(arm):return sum(v*(1 if j in arm else -1) for j,v in gains.items())
    scores=[contrast(c) for c in choices]
    target=contrast(d["T"])
    tail=sum(v>=target for v in scores)
    low=[j for j in d["T"] if data[j][1]["hits"]<=9 and data[j][2]["hits"]>=54]
    out=dict(data=data,difference=target/216,counts=scores,tail=tail,low=low,
             T=d["T"],G=d["G"],passes=5*target>=216 and tail<=1 and len(low)>=2)
    save("results",out)
    print(out)
if __name__=="__main__":
    baseline()
    if sys.argv[1:]==["all"]:study()
    else:assert sys.argv[1:]==["baseline"]
