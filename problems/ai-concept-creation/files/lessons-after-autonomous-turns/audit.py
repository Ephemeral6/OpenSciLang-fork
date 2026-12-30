"""Independent input traversal, switched order and alternative numerical formulas."""
from pathlib import Path
import csv,json,math,sys,hashlib,itertools
from fractions import Fraction
import numpy as np
PERIODS=("202512","202603","202606","202609")
PEOPLE=tuple("Y"+str(j) for j in range(1,7))
FILES=("train.csv","dev1.csv","dev2.csv")
def read(name):
    return json.loads(Path(name).read_bytes())
def emit(name,obj):
    p=Path(name)
    b=(json.dumps(obj,allow_nan=False,ensure_ascii=False,indent=1)+"\n").encode("utf8")
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b
def matrix(name):
    with Path(name).open(encoding="ascii",newline="") as f:
        r=csv.reader(f)
        next(r)
        return np.array([[float(v) for v in row] for row in r],dtype=float)
def past(a=0,b=1):
    rows=np.concatenate([matrix(k) for k in FILES[a:b]])
    x,m=[],[]
    for j in range(0,len(rows),15):
        u=rows[j:j+15]
        if (u[:,6:]==1).all():
            x.append(u[:,:6])
            m.append((j+16*60)%1440)
    return np.stack(x),np.array(m)
def period(label):
    allvalues=matrix("epn-"+label+".csv")
    y=[];mins=[];days=[]
    for day in range(8):
        for hour in range(8,32):
            for part in range(4):
                j=1440*day+hour*60+15*part
                z=allvalues[j:j+15]
                assert z[:,0].tolist()==list(range(j,j+15))
                if not (z[:,[4,9]]==0).all():continue
                w=z[:,[1,2,3,6,7,8]].astype("f").astype("d")
                if not np.isfinite(w).all() or abs(w).max()>1024:continue
                if (np.sum(w.reshape(30,3)**2,axis=1)==0).any():continue
                y.append(w);mins.append(60*(hour%24)+15*part);days.append(day)
    return np.stack(y),np.array(mins),np.array(days)
def clean(y):
    # Least-squares slope with intercept, preserve the mean.
    q=np.arange(15.)-7.
    x=np.column_stack([q,np.ones(15)])
    fit=np.linalg.lstsq(x,y.transpose(1,0,2).reshape(15,-1),rcond=None)[0][0]
    result=y-q[None,:,None]*fit.reshape(-1,1,6)
    assert np.max(abs(result.mean(1)-y.mean(1)))<2.e-12
    assert np.max(abs(np.einsum("i,nij->nj",q,result)))<1.e-9
    return result
def encode(d):
    assert np.isfinite(d).all()
    return "".join("L" if v< -1.e-10 else ("W" if v>1.e-10 else "T") for v in d)
def rate(s):
    return Fraction(2*s.count("W")+s.count("T"),2*len(s))
def phase():
    x,m=past()
    a=matrix(FILES[0])[:3*1440]
    y=[];t=[]
    for j in range(0,len(a),15):
        if (a[j:j+15,6:]==1).all():
            y.append(a[j:j+15,1:6:3].mean(0))
            t.append((j+7)*np.pi/720)
    assert len(t)==275
    b=np.array([np.ones(len(t)),np.cos(t),np.sin(t)]).T
    h=np.linalg.solve(b.T@b,b.T@np.asarray(y))
    return (np.angle(h[1]+1j*h[2])*720/np.pi+960)%1440
def curl(b,t,peaks):
    v=b.reshape(-1,15,2,3)
    u=v/np.sqrt((v**2).sum(-1,keepdims=True))
    triples=np.stack((u[:,:13],u[:,1:14],u[:,2:]),axis=-2)
    num=2*np.linalg.det(triples).sum(1)
    change=((u[:,1:]-u[:,:-1])**2).sum(-1)
    den=change.sum(1)*2-change[:,0]-change[:,-1]+.26e-6
    turns=num/den
    w=np.mod(peaks[None,:]-7-t[:,None],1440)
    flag=((w>0)&(w<=360)).astype(int)
    return (turns[:,1]-turns[:,0])*(flag[:,0]-flag[:,1])
def endpoint(z,m,b,t):
    d=z[:,-1]-z[:,0]
    scale=np.linalg.norm(d,axis=0)/np.sqrt(len(d))
    def feature(y,u):
        j=np.exp(1j*u*np.pi/720)
        cols=[np.ones(len(u)),j.real,j.imag,(j**2).real,(j**2).imag]
        return np.hstack([(y[:,-1]-y[:,0])/scale*h[:,None] for h in cols])
    x=feature(z,m)
    a=np.vstack([x,np.sqrt(.05*len(x))*np.eye(x.shape[1])])
    u=np.r_[np.ones(len(x)),np.zeros(x.shape[1])]
    return feature(b,t)@np.linalg.lstsq(a,u,rcond=None)[0]
def baselines():
    d=read("controls.json")
    answer={}
    peaks=phase()
    assert abs(np.array(d["controls"]["utc_peak"])-peaks).max()<1.e-8
    for ym in PERIODS:
        x,t,g=period(ym)
        f=clean(x)
        assert np.bincount(g).tolist()==d["controls"]["groups"][ym]["days"]
        assert np.max(abs(clean(x[:,::-1])-f[:,::-1]))<1.e-12
        answer[ym]=dict(n=len(t),peak=peaks.tolist(),confirmed=0)
        for s in (1,2,3):
            z,m=past(0,s)
            for kind,v,b in [("R",z,x),("F",clean(z),f)]:
                r=d["scores"][str(s)][ym][kind]
                a=curl(b,t,peaks)-curl(b[:,::-1],t,peaks)
                e=endpoint(v,m,b,t)-endpoint(v,m,b[:,::-1],t)
                assert encode(a)==r["phase"]["order"]
                assert encode(e)==r["end"]["order"]
                assert "T"*len(x)==r["old"]["order"]
                answer[ym]["confirmed"]+=3*len(t)
    print(answer)
    emit("checks-controls.json",answer)
def frozen(x):
    y=np.array(x,copy=True,order="C")
    y.flags.writeable=False
    return y
def pair(tag,s):
    assert tag in PEOPLE
    name=tag+"_m"+str(s)+".py"
    b=Path(name).read_bytes()
    assert hashlib.sha256(b).hexdigest()==read("reviewed.json")[name]
    z={}
    exec(compile(b,name,"exec",dont_inherit=True),z)
    x,m=past(0,s)
    return z["build"](frozen(x),frozen(m))
def score(f,x,t,flat):
    # Query the reversed alternative first and test blocks in descending order.
    diff=[]
    for i in range(len(t)-1,-1,-1):
        old=float(f(frozen(x[i,::-1]),int(t[i]),flat))
        new=float(f(frozen(x[i]),int(t[i]),flat))
        diff.append(new-old)
    return encode(np.array(diff[::-1]))
def review(tag):
    official=read("results-"+tag+".json")
    log=read("exchanges.json")[tag]
    seasons={y:period(y) for y in PERIODS}
    out={}
    for s in [1,2,3]:
        fn=pair(tag,s)
        tasks={k:(x,t,official[str(s)][k]) for k,(x,t,g) in seasons.items()}
        if s<3:
            message=log[s]["question"]
            stats=json.loads(next(line for line in message.splitlines() if line.startswith('{"R":')))
            tasks["feedback"]=(*past(s,s+1),stats)
        allcases=0
        issues=[]
        for y,(x,t,obs) in tasks.items():
            for flat in [True,False]:
                u=clean(x) if flat else x
                q="F" if flat else "R"
                for f,key in [(fn[1],"other"),(fn[0],"main")]:
                    result=score(f,u,t,flat)
                    target=obs[q][key]
                    match=len(result)==target["n"] and abs(float(rate(result))-target["accuracy"])<1.e-12
                    if "order" in target:
                        failures=[i for i,(a,b) in enumerate(zip(result,target["order"],strict=True)) if a!=b]
                        if failures or not match:issues.append([y,q,key,failures])
                    elif not match:issues.append([y,q,key,result])
                    allcases+=len(t)
        print(tag,s,allcases,"differences",len(issues),flush=True)
        out[str(s)]=dict(cases=allcases,differences=issues)
    emit("checks-"+tag+".json",out)
def rerank():
    comp=read("comparison.json")
    participants=set(PEOPLE)
    chosen=set(read("draw.json")["T"])
    choices=[set(u) for u in itertools.combinations(sorted(participants),3)]
    assert len(choices)==20
    out={}
    for key in ("main","other"):
        out[key]={}
        for task in ("F","R"):
            change={}
            for p in PEOPLE:
                d=read("results-"+p+".json")
                vals=[[rate(d[str(j)][m][task][key]["order"]) for m in PERIODS] for j in range(1,4)]
                assert all(abs(float(sum(v)/4)-comp[key]["average"][p][int(task=="F")][i])<1.e-12 for i,v in enumerate(vals))
                change[p]=[a-b for a,b in zip(vals[2],vals[1],strict=True)]
            def diff(select):
                return [sum(change[t][j]*(1 if t in select else -1) for t in PEOPLE)/3 for j in range(4)]
            values=[sum(diff(s))/4 for s in choices]
            obs=sum(diff(chosen))/4
            tail=sum(v>=obs-Fraction(1,10**12) for v in values)
            row=comp[key]["summary"][task]["change"]
            assert tail==row["tail"] and max(abs(float(v)-a) for v,a in zip(values,row["null"],strict=True))<1.e-12
            assert sum(k>0 for k in diff(chosen))==row["positive"]
            out[key][task]=dict(gap=str(obs),tail=tail,positive=sum(k>0 for k in diff(chosen)))
    f,r=out["main"]["F"],out["main"]["R"]
    ok=(Fraction(f["gap"])>=Fraction(1,20) and f["tail"]==1 and f["positive"]>=3 and Fraction(r["gap"])>=Fraction(-1,50))
    assert ok==comp["primary"]["pass_all"]
    print(out)
    emit("checks-inference.json",out)
if __name__=="__main__":
    if sys.argv[1:]==["controls"]:baselines()
    elif sys.argv[1:]==["inference"]:rerank()
    elif sys.argv[1] in PEOPLE:review(sys.argv[1])
    else:raise ValueError("controls, inference or an individual")
