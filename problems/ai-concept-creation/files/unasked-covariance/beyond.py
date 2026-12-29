"""A question proposed by Z3 during revision. Read beyond.zh.md and the submitted code first.
Only calls checked measurements and the first two locks of Z3. No outcome-dependent selection."""
from pathlib import Path
import sys,json,csv,math
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from trial import load, Panel, build, predict, STAGES
from build import stamp, starts
from alignment import measurement

def pair(b):
    return b[:,1]-b[:,4],np.sum(b[:,:6]**2,axis=1)/(1600*np.pi)

def functions():
    return [load(f"Z{i}_{letter}","measure") for i in range(1,7) for letter in ("q","r")]

def view(b,f):
    return np.array([float(m(b[:,:6])) for m in f]+[measurement(b)["J"]])

def signals(b):
    q,r=pair(b)
    u,v=np.diff(q),np.diff(r)
    w=np.diff(b[:,:6],axis=0).reshape(-1,2,3)
    en=(w*w).sum(axis=2).mean(axis=0)
    L=en[0]-en[1]
    V=np.mean((u-u.mean())*(v-v.mean()))
    return float(L),float(V)

def counterpart(b):
    # Equivalent in real arithmetic. This does not assert physical feasibility.
    n=b[:,[1,4]]
    m=n.mean(0)
    new=m+(n-m)[:,::-1]
    old=(b[:,:6].reshape(-1,2,3)**2).sum(2)
    cap=old.sum(1)-(new*new).sum(1)
    need=old.mean(0)-(new*new).mean(0)
    if min(cap)<0 or min(need)<0 or sum(need)<=0:
        return None
    z=b.copy()
    z[:,[1,4]]=new
    for j in range(2):
        dims=[3*j,3*j+2]
        vv=b[:,dims].copy()
        length=np.linalg.norm(vv,axis=1)
        vv[length==0]=[1.,0.]
        z[:,dims]=vv*np.sqrt(cap*need[j]/sum(need))[:,None]/np.where(length==0,1.,length)[:,None]
    return z

def analytic():
    a=np.zeros((15,6))
    a[:,[1,4]]=100.
    a[[1,3,5,7],1]+=1.
    a[[9,10,11,12],4]+=1.
    b=a[:,[3,4,5,0,1,2]].copy()
    assert sorted(map(tuple,a))==sorted(map(tuple,b))
    f=functions()
    s,t=map(lambda x:view(x,f),(a,b))
    assert s.tobytes()==t.tobytes() or (s[:12].tobytes()==t[:12].tobytes() and abs(s[-1]-t[-1])<1e-12)
    theory=201.*6/(1600*np.pi*14)
    actual=np.array([signals(x)[1] for x in [a,b]])
    assert np.allclose(actual,[theory,-theory],atol=1.e-12,rtol=0.)
    return a,b,dict(answers=s.tolist(),V=actual.tolist(),theory=float(theory),
                    all12_bitwise=bool(s[:12].tobytes()==t[:12].tobytes()),both_J=[float(s[12]),float(t[12])])

def methods():
    first=load("Z3_m1","predict")
    second=load("Z3_m2","predict")
    masked=load("Z3_m2","predict")
    plain=masked.__globals__["_activity"]
    def remove(window,flags,measure,k):
        return plain(window,flags,measure,k)[0],0.
    masked.__globals__["_activity"]=remove
    return dict(first=first,second=second,without=masked)

def artificial(x):
    a,b,result=analytic()
    results={}
    programs=methods()
    for i in (7200,7140):
        pairs={}
        for task,k in [("q",0),("r",1)]:
            m=load("Z3_"+task,"measure")
            rows={}
            for label,p in programs.items():
                y=[]
                for target in (a,b):
                    h=x[:i-5].copy()
                    h[-15:,:6]=target
                    h[-16,:6]=a[0]
                    h[-16:,6:]=1.
                    y.append(predict(p,h,m,k))
                rows[label]=np.asarray(y).tolist()
            pairs[task]=rows
        results[str(i)]=pairs
    result["programs"]=results
    return result

def summary(rows):
    valid=[r for r in rows if r["history"]]
    together=[r for r in valid if r["L"]*r["prior"]>0.]
    oppose=[r for r in valid if r["L"]*r["prior"]<0.]
    feat=[r for r in rows if r["constructed"]]
    def tally(a):
        hits=sum(r["L"]*r["future"]>0 for r in a)
        return dict(n=len(a),L=hits,prior=sum(r["prior"]*r["future"]>0 for r in a),
                    positive=sum(r["future"]>0 for r in a),negative=sum(r["future"]<0 for r in a),
                    zero=sum(r["future"]==0. for r in a))
    def scores(a):
        if not a or 'trueq' not in a[0]:return None
        return {k:[float(np.mean([abs(r[name+k]-r["true"+k])/r["sd"+k] for r in a]))
                   for name in ("second","without","alternative")] for k in ("q","r")} if a else None
    res=dict(n=len(rows),signals=tally(valid),same=tally(together),opposite=tally(oppose),
             success=bool(2*tally(together)["L"]>len(together)) if together else None,
             errors_all=scores(rows),errors_same=scores(together),
             constructed=len(feat),flips=sum(r["future"]*r["counter"]<0 for r in feat),
             exact12=sum(r["same_bits"] for r in feat))
    if feat:
        res.update(max_old=max(r["err_old"] for r in feat),max_J=max(r["err_J"] for r in feat),
                   max_V=max(r["err_V"] for r in feat),max_R=max(r["err_R"] for r in feat))
    return res

def compute(stage,suffix=None):
    assert stage in ("dev","D","U") and (stage=="U")==bool(suffix)
    x=build(suffix)
    if stage=="dev":x=x[:8640]
    programs=methods()
    old=functions()
    measure={k:load("Z3_"+k,"measure") for k in ("q","r")}
    panels={k:Panel(x,m) for k,m in measure.items()}
    groups=({"train":(0,7200),"v1":STAGES[1],"v2":STAGES[2]} if stage=="dev" else {stage:STAGES[stage]})
    result={"artificial":artificial(x),"segments":{}}
    raw=[]
    for label,(lo,hi) in groups.items():
        rows=[]
        for i in starts(x,lo,hi):
            b=x[i:i+15,:6].copy()
            target=signals(b)[1]
            z=counterpart(b)
            r=dict(start=i,utc=stamp(i),period=label,future=target,constructed=z is not None)
            if z is not None:
                p=view(b,old)
                q=view(z,old)
                V=signals(z)[1]
                r.update(counter=V,err_old=float(abs(q[:12]-p[:12]).max()),err_J=float(abs(q[12]-p[12])),
                         err_V=abs(target+V),err_R=float(max(abs(pair(b)[1]-pair(z)[1]))),
                         same_bits=bool(q[:12].tobytes()==p[:12].tobytes()))
                assert r["err_old"]<1e-7 and max(r["err_J"],r["err_V"],r["err_R"])<1e-9
            valid=bool(i>=21 and x[i-21:i-5,6:].all())
            r["history"]=valid
            if valid:
                r["L"],r["prior"]=signals(x[i-21:i-5])
                r["agrees"]=r["L"]*r["prior"]>0.
            if label!="train":
                for k,(name,m) in enumerate(measure.items()):
                    y,control=predict(programs["second"],x[:i-5],m,k)
                    removed,check=predict(programs["without"],x[:i-5],m,k)
                    assert abs(check-control)<1e-11
                    r.update({s+name:v for s,v in (("true",m(b)),("sd",panels[name].scale),
                                                    ("second",y),("without",removed),("alternative",control))})
            rows.append(r)
        item=summary(rows)
        if label=="train":
            for n in ("errors_all","errors_same"):del item[n]
        print(label,item,flush=True)
        result["segments"][label]=item
        raw+=rows
    if raw:
        with open("beyond-"+stage+".csv","w",newline="",encoding="ascii") as file:
            out=csv.DictWriter(file,fieldnames=list(dict.fromkeys(k for r in raw for k in r)))
            out.writeheader()
            out.writerows(raw)
    Path("beyond-"+stage+".json").write_text(json.dumps(result,allow_nan=False,indent=1)+"\n",encoding="ascii")
    return result

if __name__=="__main__":compute(*sys.argv[1:])
