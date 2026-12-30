"""Participant-proposed sign claims. Reads arrays only. Does not load their programs."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
from datetime import datetime,timezone,timedelta
MONTHS=("202512","202603","202606","202609")

def store(name,value):
    b=(json.dumps(value,ensure_ascii=False,indent=1,allow_nan=False)+"\n").encode("utf8")
    p=Path(name)
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b

def load(folder,t):
    name="train.csv" if t=="train" else "epn-"+t+".csv"
    path=Path(name) if t=="train" else Path(folder,name)
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads(Path("sources.json").read_bytes())[name]
    b=np.loadtxt(path,delimiter=",",skiprows=1)
    if t=="train":
        assert b.shape==(7200,8)
        z=b[:,:6].reshape(-1,2,3)
        ok=b[:,6:]==1
        start=960
    else:
        assert b.shape==(12960,11)
        assert np.array_equal(b[:,0],np.arange(12960))
        v=b[480:12000,1:].reshape(-1,2,5)
        z=v[:,:,:3].astype(np.float32).astype(float)
        ok=(v[:,:,3]==0)&np.isfinite(z).all(2)&(abs(z).max(2)<=1024)&(np.linalg.norm(z,axis=2)>0)
        start=480
    valid=np.flatnonzero(ok.reshape(-1,30).all(1))
    return z.reshape(-1,15,2,3)[valid],(15*valid+start)%1440,valid//96

def area(b,kind=1):
    x=b[:,:,:,(0,2)].reshape(len(b),15,4)
    if kind==0:
        v=np.diff(x,axis=1)
        v=v-v.mean(1,keepdims=True)
    else:
        r=np.arange(-7.,8.)
        z=np.vander(r,kind+1)
        q=np.linalg.qr(z)[0]
        v=x-q@(q.T@x)
    n=v[:,:,1::2]
    e=v[:,:,::2]
    return np.sum(e[:,:-1]*n[:,1:]-e[:,1:]*n[:,:-1],axis=1)

def count(a):
    pos=int((a>1e-12).sum())
    neg=int((a< -1e-12).sum())
    assert len(a) and np.isfinite(a).all()
    return dict(n=len(a),positive=pos,negative=neg,ties=len(a)-pos-neg,accuracy=.5+.5*(pos-neg)/len(a))

def evaluate(b,t,offset=4,end=22):
    records={}
    for j,sat in enumerate(("19","18")):
        hour=(t/60-j*offset)%24
        records[sat]=[count(b[(hour>=10)&(hour<16),j]),count(-b[(hour>=18)&(hour<end),j])]
    return records

def run(folder):
    data={}
    for tag in ("train",*MONTHS):
        b,t,d=load(folder,tag)
        main=area(b)
        assert np.max(abs(main+area(b[:,::-1])))<1.e-8
        record=dict(n=len(b),main=evaluate(main,t),wide=evaluate(main,t,4,24),
                  quadratic=evaluate(area(b,2),t),increments=evaluate(area(b,0),t),
                  leave_day=[evaluate(main[d!=day],t[d!=day]) for day in sorted(set(d))],
                  shifts=[evaluate(main,t,h)["18"] for h in range(24)])
        data[tag]=record
        print(tag,len(b),[(v["positive"],v["n"],round(v["accuracy"],3)) for group in record["main"].values() for v in group])
    def allcells(which):
        return [v for tag in MONTHS for g in data[tag][which].values() for v in g]
    stats={}
    for field in ("main","wide","quadratic","increments"):
        values=allcells(field)
        rates=[v["accuracy"] for v in values]
        stats[field]=dict(min_count=min(v["n"] for v in values),smallest=min(rates),largest=max(rates),
                          mean=float(np.mean(rates)),favorable=sum(r>.5 for r in rates),tied=sum(v["ties"] for v in values))
    stats["passes"]=(stats["main"]["smallest"]>.5 if stats["main"]["min_count"]>=100 else None)
    shift=[float(np.mean([v["accuracy"] for k in MONTHS for v in data[k]["shifts"][h]])) for h in range(24)]
    leave=[v["accuracy"] for k in MONTHS for entry in data[k]["leave_day"] for c in entry.values() for v in c]
    stats.update(leave_min=min(leave),leave_n=len(leave),shifts=shift)
    print(stats)
    store("result.json",dict(panels=data,summary=stats))

def stamp(s):
    return datetime.fromisoformat(s.replace("Z","+00:00"))

def forward(folder,public):
    epoch=stamp("2026-12-30T00:15:00Z")
    assert datetime.now(timezone.utc)>=epoch+timedelta(minutes=90)
    table=[]
    for name,sat in (("primary",19),("secondary",18)):
        rows=json.loads(Path(folder,name+"-late.json").read_bytes())
        keys={stamp(v["time_tag"]):v for v in rows}
        assert len(keys)==len(rows)
        def read(t):
            row=keys.get(t)
            if row is None or row.get("satellite")!=sat or row.get("arcjet_flag") is not False:return None
            try:v=np.array([row[k] for k in ("He","Hp","Hn")],dtype=float)
            except (TypeError,ValueError,KeyError):return None
            return v.tolist() if np.isfinite(v).all() and abs(v).max()<1000 else None
        table.append([read(epoch+timedelta(minutes=i)) for i in range(90)])
    report=[]
    for j in range(6):
        start=epoch+timedelta(minutes=15*j)
        q=dict(start=start.isoformat(),enough_lead=start>=stamp(public)+timedelta(minutes=5))
        pairs=list(zip(*(a[15*j:15*j+15] for a in table)))
        q["missing"]=[i for i,key in enumerate(pairs) if None in key]
        if q["enough_lead"] and not q["missing"]:
            a=area(np.array([pairs]))
            s=float(a[0,1])
            q.update(S=s,points=1. if s< -1.e-12 else (0. if s>1.e-12 else .5))
        report.append(q)
    eligible=[x for x in report if "points" in x]
    total=sum(v["points"] for v in eligible)
    v=dict(public=public,records=report,scored=len(eligible),total=total,passes=(total>=4 if len(eligible)==6 else None))
    store("live-phase.json",v)
    print(v)
if __name__=="__main__":
    if sys.argv[1]=="future":forward(*sys.argv[2:])
    else:run(sys.argv[1])
