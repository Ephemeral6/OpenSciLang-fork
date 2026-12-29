"""Check saved witnesses and forecasts with a separate feed reader and score calculation.
The candidate instruments and forecast functions are the original reviewed programs.
This check does not rerun the witness searches or verify private exploration."""
import csv, json, math, sys, hashlib
from pathlib import Path
from datetime import datetime,timedelta,timezone
from itertools import combinations
import numpy as np

TAGS=tuple(f"X{j}" for j in range(1,7))
PANELS={"D2":(10140,10320,"bridge"),"U2":(10440,10620,"final")}
CLOCK=datetime(2026,12,22,16,tzinfo=timezone.utc)
KEYS=("main","alternative","recent","last","median","clock")

def js(f):return json.loads(Path(f).read_bytes())

def series(tag):
    hi=PANELS[tag][1] if tag!="dev" else 10065
    x=np.zeros((hi,8))
    for col,(name,sat) in enumerate([("primary",19),("secondary",18)]):
        for suffix in (["dev",PANELS[tag][2]] if tag!="dev" else ["dev"]):
            f=name+"-"+suffix+".json"
            if suffix!="dev":
                meta=js("capture-"+suffix+".json")["sources"][name]
                assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==meta["digest"]
            seen=set()
            for row in js(f):
                dt=datetime.fromisoformat(row["time_tag"].replace("Z","+00:00"))
                q=(dt-CLOCK).total_seconds()/60
                if q<0 or q>=hi or (q<10065)!=(suffix=="dev"):continue
                assert q.is_integer() and q not in seen
                seen.add(q)
                vals=[row.get(v) for v in ("He","Hp","Hn")]
                if (row.get("satellite")==sat and row.get("arcjet_flag") is False
                        and all(v is not None and math.isfinite(v) and -1000<v<1000 for v in vals)):
                    x[int(q),3*col:3*col+3]=vals
                    x[int(q),col+6]=1
        flag=x[:,col+6]>0
        assert flag[0]
        last=np.maximum.accumulate(np.where(flag,np.arange(hi),0))
        x[:,3*col:3*col+3]=x[last,3*col:3*col+3]
    x.flags.writeable=False
    return x

def valid(x):
    ok=x[:,6:].reshape(-1,30).min(1)>0
    return [i*15 for i,g in enumerate(ok) if g]

def loaded(filename,key):
    b=Path(filename).read_bytes()
    assert hashlib.sha256(b).hexdigest()==js("reviewed.json")[filename]
    ns={}
    exec(compile(b.decode("utf-8-sig"),filename,"exec",dont_inherit=True),ns)
    return ns[key]

def earlier(b):
    a,c=b[:,1],b[:,4]
    h,k=np.mean(a),np.mean(c)
    g=np.einsum("ij,ij->i",b[:,:3],b[:,:3])
    l=np.einsum("ij,ij->i",b[:,3:],b[:,3:])
    u,v=np.mean(g),np.mean(l)
    mag=(u+v)/(1600*np.pi)
    old=[(h+k)/2,u-v,mag,h-k,h-k,mag,h-k,(u+v)/2,(h+k)/2,u-v,h,v/(800*np.pi)]
    p,q=np.diff(a),np.diff(c)
    if min(np.linalg.norm(z-z.mean()) for z in (p,q))<1e-10:
        j=0.
    else:
        j=(np.corrcoef(p,q)[0,1]-np.corrcoef(p,-q[::-1])[0,1])/2
    w=np.cov(np.diff(a-c),np.diff((g+l)/(1600*np.pi)),ddof=0)[0,1]
    return old+[j,w]

def reader():
    return [loaded(t+f"_w{i}.py","measure") for i in (1,2) for t in TAGS]

def complete(b,w):
    values=earlier(b)+[float(m(b)) for m in w]
    return np.asarray(values)

def tabulate(x,idx,w):
    arr=np.asarray([complete(x[j:j+15,:6],w) for j in idx])
    training=arr[np.array(idx)<7200]
    assert training.shape==(465,26) and np.min(training.std(0))>1.e-6
    return arr,training.mean(0),training.std(0)

def observe_indices(tag_id,level):
    if level==0:return slice(0,12)
    if level==1:return slice(0,20)
    if level==3:return [j for j in range(20) if j!=tag_id+14]
    return [j for j in range(26) if j!=tag_id+20]

def compare(a,b,rel=5e-10,abs0=2e-10):
    return math.isclose(float(a),float(b),rel_tol=rel,abs_tol=abs0)

def decision(z,b,row,col,level,w,sd,origin,idx,out):
    assert z["calls"]<=5001
    if "error" in z:
        assert not z["success"]
        out["errors"]+=1
        return False
    twin=np.asarray(z["twin"])
    assert twin.shape==(15,6) and np.isfinite(twin).all()
    d=(complete(twin,w)-origin)/sd
    a=np.abs(d[observe_indices(col,level)]).max()
    gap=abs(d[col+(14 if level in (0,3) else 20)])
    v=(twin-b).ravel()
    peak=max(abs(v))
    rms=np.linalg.norm(v)/math.sqrt(90)
    for key,val in [("old",a),("gap",gap),("bound",peak),("rms",rms)]:
        if not compare(val,z[key],abs0=2.e-8):
            raise ValueError((idx,row,key,val,z[key]))
        out["max_recomputed_change"]=max(out["max_recomputed_change"],float(abs(val-z[key])))
    success=bool(a<=1e-7 and gap>=.1 and peak<=5 and rms<=3)
    stored=(z["old"]<=1e-7 and z["gap"]>=.1 and z["bound"]<=5 and z["rms"]<=3)
    assert stored==z["success"]
    if success!=stored:
        out["roundoff"].append([*idx,row,float(a),float(gap),float(peak),float(rms)])
    out["twins"]+=1
    return stored

def candidate(tag,section,x,w,idx,values,mu,sd,out):
    a=TAGS.index(tag)
    records=js(section+"-"+tag+".json")
    controls=js("tool-"+section+"-"+tag+".json")
    start,end,_=PANELS[section]
    tests=[i for i in idx if start<=i<end]
    assert tests==js("capture-"+PANELS[section][2]+".json")["eligible"]
    for version in ("4","3","2","1"):
        first=version=="1"
        col=a+(14 if first else 20)
        m=w[col-14]
        program=loaded(tag+"_m"+version+".py","predict")
        report=records[version]["report"]
        rows=records[version]["rows"]
        assert report["pr"]==report["n"]==len(tests)==len(rows)
        assert compare(mu[col],report["mean"]) and compare(sd[col],report["sd"])
        losses={k:[] for k in KEYS}
        banks={"seen":0 if first else 1}
        if not first:banks["blind"]=2
        count={k:0 for k in banks}
        for i,r in zip(tests[::-1],rows[::-1]):
            assert r["start"]==i
            pos=idx.index(i)
            b=x[i:i+15,:6]
            h=x[:i-5].copy()
            h.flags.writeable=False
            forecast=program(h,lambda v:float(m(v)))
            out["predictions"]+=1
            same=[]
            eligible=[]
            for j,d in zip(idx,values[:,col]):
                if j+14>=i-5:break
                eligible.append(d)
                t=abs((i-j)%1440)
                if min(t,1440-t)<=60:same.append(d)
            check=[*forecast,m(h[-15:,:6]),m(np.repeat(h[-1:,:6],15,axis=0)),
                  np.median(eligible),np.median(same or eligible)]
            truth=values[pos,col]
            assert compare(r["true"],truth)
            for key,value in zip(KEYS,check):
                assert compare(r[key],value),(key,r[key],value)
                losses[key].append(abs(value-truth)/sd[col])
            for k,level in banks.items():
                count[k]+=decision(r[k],b,i,a,level,w,sd,values[pos],[tag,version,k],out)
        if tests:
            for k in KEYS:assert compare(np.mean(losses[k]),report[k])
            for k in banks:assert count[k]==report[k]
    assert controls["n"]==len(tests)
    for key,bank in controls["banks"].items():
        level=int(key[1:])
        for name,res in bank.items():
            pairs=res["items"]
            assert [r["start"] for r in pairs]==tests
            vc=[0]*4
            for i,r in zip(tests,pairs):
                z=decision(r,x[i:i+15,:6],i,a,level,w,sd,values[idx.index(i)],[tag,key,name],out)
                if z:
                    for j,n in enumerate(controls["budgets"]):vc[j]+=r["calls"]<=n
            assert vc==res["counts"]
            assert sum(r["calls"] for r in pairs)==res["calls"]
            assert sum("error" in r for r in pairs)==res["errors"]

def confirm_banks():
    x=series("dev")
    idx=[j for j in valid(x) if j<7200]
    z=np.array([earlier(x[i:i+15,:6]) for i in idx])
    assert np.linalg.matrix_rank(z[:,:12],tol=1e-8)==4
    print("Initial controls",z.shape,z.mean(0).tolist(),z.std(0).tolist())

def allocation():
    readers=js("results-U2.json")
    labels=[t for t in TAGS if readers["roles"][t]=="T"]
    assert len(labels)==3
    for key,bank in (("primary","blind"),("known_diagnostic","seen")):
        deltas={}
        n=[]
        for r in ("D2","U2"):
            counts=[]
            for t in TAGS:
                values=js(f"{r}-{t}.json")
                scores=[]
                for j in ("3","4"):
                    z=[i[bank]["success"] for i in values[j]["rows"]]
                    if not z:return dict(incomplete=True)
                    scores.append(sum(z)/len(z))
                    counts.append(len(z))
                deltas.setdefault(t,[]).append(scores[1]-scores[0])
            assert len(set(counts))==1
            n.append(counts[0])
        def score(group,k):
            return sum((1 if t in group else -1)*deltas[t][k] for t in TAGS)/3
        def avg(group):return .5*(score(group,0)+score(group,1))
        obs=avg(labels)
        tail=sum(avg(g)>=obs-1.e-12 for g in combinations(TAGS,3))
        assert compare(obs,readers[key]["average"]) and tail==readers[key]["tail"]
        assert n==readers[key]["n"]
    return dict(permutations=20,contrasts=2)

def run(section):
    x=series(section)
    idx=valid(x)
    w=reader()
    values,mu,sd=tabulate(x,idx,w)
    out=dict(twins=0,errors=0,roundoff=[],predictions=0,max_recomputed_change=0.)
    for tag in TAGS[::-1]:
        candidate(tag,section,x,w,idx,values,mu,sd,out)
    if section=="U2":out["allocation"]=allocation()
    print(out)
    Path(f"independent-{section}.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")

if __name__=="__main__":
    if sys.argv[1]=="dev":confirm_banks()
    else:run(sys.argv[1])
