"""Second calculation. Reconstruct timestamps, masks, eligible windows and reference rules.
Reverse program order and recompute statistics and the blocked teaching comparison."""
from pathlib import Path
import csv, json, sys, math, statistics
from datetime import datetime,timezone
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from trial import load
from build import build

refnames=("recent","day","median","clock","analog")
median=statistics.median
def js(p):
    return json.loads(Path(p).read_bytes())

def reconstruct(suffix=None):
    n=10620 if suffix is not None else 10065
    origin=datetime(2026,12,22,16,tzinfo=timezone.utc)
    x=np.full((n,8),np.nan)
    x[:,6:]=0
    for name,sat,j in [("secondary",18,1),("primary",19,0)]:
        for period in (["dev",suffix] if suffix else ["dev"]):
            buf=js(name+"-"+period+".json")
            for row in buf:
                u=datetime.fromisoformat(row["time_tag"].replace("Z","+00:00"))
                minutes=(u-origin).total_seconds()/60
                assert minutes==int(minutes)
                t=int(minutes)
                if not (0<=t<n) or (t<10065)!=(period=="dev"):continue
                if row["satellite"]!=sat or row.get("arcjet_flag") is not False:continue
                v=[row.get(key) for key in ["He","Hp","Hn"]]
                if all(a is not None and -1000<float(a)<1000 for a in v):
                    assert x[t,6+j]==0
                    x[t,3*j:3*j+3]=v
                    x[t,6+j]=1
    for col in range(6):
        values=x[:,col]
        fill=np.maximum.accumulate(np.where(np.isfinite(values),np.arange(n),-1))
        assert fill.min()>=0
        x[:,col]=values[fill]
    return x

def nearclock(i,j):
    off=(i-j)%1440
    return min(off,1440-off)<=60

def feature(x,i):
    past=x[i-20:i-5,:6]
    ang=math.radians((i%1440)/4)
    return [*past.mean(0),*(past[14]-past[0]),math.sin(ang),math.cos(ang)]

def refs(x,m,y,I):
    features={j:feature(x,j) for j in y if j>=30}
    z={}
    for i in I:
        # j+14 at or before i-6, hence j<=i-20
        seen=[j for j in y if j<=i-20]
        eligible=[j for j in seen if j>=30]
        old=np.array([features[j] for j in eligible])
        mean=old.mean(0)
        sd=old.std(0)
        sd[sd==0]=1.
        new=(np.asarray(features[i])-mean)/sd
        dis=np.linalg.norm((old-mean)/sd-new,axis=1)
        near=[p for d,p in sorted(zip(dis,eligible))[:17]]
        same=[y[p] for p in seen if nearclock(i,p)]
        z[i]=[m(x[i-20:i-5,:6]),m(x[i-1440:i-1425,:6]),median([y[j] for j in seen]),
              median(same) if same else median([y[j] for j in seen]),median([y[j] for j in near])]
    return z

def perms(pairs):
    def score(seq):
        return math.fsum((g-t)/(g+t) if g+t else 0. for g,t in seq)
    observed=score(pairs)
    values=[]
    for mask in range(2**len(pairs)):
        values.append(score([(t,g) if (mask>>k)&1 else (g,t) for k,(g,t) in enumerate(pairs)]))
    return sum(v>=observed-1.e-12 for v in values)

def check(stage,suffix=None):
    assert (stage=="D" and not suffix) or (stage=="U" and suffix)
    x=reconstruct(suffix)
    assert np.array_equal(x,build(suffix))
    good=np.flatnonzero(x[:,6:].reshape(-1,30).sum(axis=1)==30)*15
    dev=[j for j in good if 7200<=j<8640]
    I=[int(j) for j in good if (8640<=j<10065 if stage=="D" else j>=10320)]
    data=js(f"measures-{stage}.json")
    assert I==data["eligible"] and len(dev)==88
    with open(f"paths-{stage}.csv",encoding="ascii",newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==12*len(I)
    pairs={"q":[],"r":[]}
    maxdiff=0.
    count=0
    repeated=0
    def close(a,b):
        nonlocal maxdiff,count
        delta=abs(float(a)-float(b))
        if not math.isclose(float(a),float(b),rel_tol=2.e-9,abs_tol=2.e-9):
            raise AssertionError((a,b,delta))
        maxdiff=max(maxdiff,delta)
        count+=1
    for a in range(6,0,-1):
        z="Z"+str(a)
        print("checking",stage,z,flush=True)
        group=data["groups"][z]
        for key in ("r","q"):
            p=group[key]
            m=load(z+"_"+key,"measure")
            y={int(i):float(m(x[i:i+15,:6].copy())) for i in good}
            sd=statistics.pstdev([v for j,v in y.items() if j<7200])
            close(sd,p["sd"])
            reference=refs(x,m,y,dev+I)
            candidates=[statistics.mean([abs(reference[i][j]-y[i]) for i in dev])/sd for j in range(5)]
            assert p["method"]==refnames[candidates.index(min(candidates))]
            for n,v in zip(refnames,candidates):close(p["dev"][n],v)
            actual={int(row["start"]):row for row in rows if row["Z"]==z and row["question"]==key}
            assert sorted(actual)==I
            procedures={(role,v):load(group["arms"][role]+"_m"+str(v),"predict")
                        for role in ("G","T","Z") for v in ([3] if key=="r" else [3,2,1])}
            if suffix:
                fixed=np.loadtxt(z+"_fixed.csv",delimiter=",",skiprows=1)
                assert fixed.shape==(20,2)
            for i in reversed(I):
                row=actual[i]
                close(row["sd"],sd)
                close(row["true"],y[i])
                close(row["selected"],row[p["method"]])
                for n,v in zip(refnames,reference[i]):close(row[n],v)
                for (role,v),fn in procedures.items():
                    h=x[:i-5].copy()
                    h.flags.writeable=False
                    main,alt=fn(h,m,int(key=="r"))
                    close(row[role+str(v)],main)
                    if v==3:close(row[role+"alt"],alt)
                    repeated+=1
                if suffix:
                    close(row["fixed"],fixed[(i-10320)//15,int(key=="r")])
                    close(row["fixedClock"],median([y[j] for j in y if j<8640 and nearclock(i,j)]))
            values={}
            for name,r in p["scores"].items():
                residual=[float(actual[i][name])-y[i] for i in I]
                v=statistics.mean(list(map(abs,residual)))
                close(r["mae"],v)
                close(r["bias"],statistics.mean(residual))
                close(r["standard"],v/sd)
                values[name]=v/sd
            pairs[key].append((values["G3"],values["T3"]))
            assert p["author_test"]==bool(0<min(values["Zalt"],values["selected"]) and values["Z3"]<=.9*min(values["Zalt"],values["selected"]))
    for key,lst in pairs.items():
        assert perms(lst)==data[key]["tail"]
        for arm,col in zip(("G","T"),zip(*lst)):
            close(data[key][arm],statistics.mean(col))
    return dict(stage=stage,n=len(I),rows=len(rows),comparisons=count,reverse_calls=repeated,
                max_absolute_difference=maxdiff,tail={k:perms(v) for k,v in pairs.items()})

if __name__=="__main__":
    res=check(*sys.argv[1:])
    print(res)
    Path("audit-"+sys.argv[1]+".json").write_text(json.dumps(res,allow_nan=False,indent=1)+"\n",encoding="ascii")
