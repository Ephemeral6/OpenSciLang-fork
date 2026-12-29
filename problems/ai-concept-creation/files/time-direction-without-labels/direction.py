"""Paired orientation tests. Run on the instrument files only after human review."""
from pathlib import Path
import json, sys, itertools
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from supply import save,MONTHS,archive
from instruments import sha,names

def methods():
    manifest=json.loads(Path("instruments.json").read_bytes())
    f=[]
    for name in names():
        data=Path(name).read_bytes()
        assert sha(data)==manifest[name]
        if name.endswith(".py"):
            ns={}
            exec(compile(data,name,"exec",dont_inherit=True),ns)
            f.append(ns["observe" if name=="known1.py" else "measure"])
    return f
def train():
    return np.loadtxt("train.csv",delimiter=",",skiprows=1)
def eligible(x,lo,hi):
    assert (hi-lo)%15==0 and lo>=0 and hi<=len(x)
    return np.arange(lo,hi,15)[x[lo:hi,6:].reshape(-1,15,2).all((1,2))]

def dictionary(b):
    field=b.reshape(15,2,3)
    a=1000*field/np.linalg.norm(field,axis=2,keepdims=True)
    z=np.diff(a.reshape(15,6),axis=0)
    p=z[:-1];q=z[1:]
    energy=(p*p+q*q).sum(0)
    det=p.T@q-q.T@p
    i,j=np.triu_indices(6,1)
    return 2*det[i,j]/(energy[i]+energy[j]+.26)

def block(b,fs):
    b.setflags(write=False)
    return np.concatenate([fs[0](b),np.array([f(b) for f in fs[1:]]),b[-1]-b[0],b.ravel(),dictionary(b)])
def pairs(x,indices,fs):
    def one(i):
        b=x[i:i+15,:6].copy()
        z=block(b,fs);r=block(b[::-1],fs)
        return np.stack([z,r],axis=0)
    z=np.array([one(i) for i in indices]).reshape(-1,2,137)
    assert np.isfinite(z).all()
    return z
def basis(minutes):
    t=np.remainder(minutes+7-960,1440)*np.pi/720.
    return np.column_stack((np.ones(len(minutes)),np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)))
def groups():
    a=list(range(20,26))
    ans=dict(new=a,old=list(range(20)),no_clock=a,end=list(range(26,32)),
             all_raw=list(range(32,122)),areas=list(range(122,137)))
    for j,k in enumerate(a,1):
        ans["omit"+str(j)]=[q for q in a if q!=k]
        ans["solo"+str(j)]=[k]
    return ans
def design(d,minutes,col_n,used,rms):
    h=basis(minutes)[:,:col_n]
    return np.hstack([(d[:,used]/rms[used])*f[:,None] for f in h.T])
def fit(y,minutes):
    n=len(y)
    d=(y[:,0]-y[:,1])*.5
    sd=y[:,0].std(0)
    rms=np.sqrt(np.mean(d*d,axis=0))
    keep=(sd>0.)&(rms>1.e-7*sd)
    out=dict(rms=rms.tolist(),sd=sd.tolist(),models={})
    for key,all_j in groups().items():
        used=[j for j in all_j if keep[j]]
        h=1 if key=="no_clock" else 5
        u=design(d,minutes,h,used,rms)
        w=np.linalg.solve((u.T@u)/n+.05*np.eye(u.shape[1]),u.mean(0))
        assert np.isfinite(w).all()
        out["models"][key]=dict(used=used,h=h,beta=w.tolist())
    assert out["models"]["old"]["used"]==[]
    return out
def margins(y,minutes,model):
    d=(y[:,0]-y[:,1])*.5
    result={}
    for key,m in model["models"].items():
        u=design(d,minutes,m["h"],m["used"],np.array(model["rms"]))
        result[key]=u@np.asarray(m["beta"])
    return result
def correct(a):
    return .5+.5*((a>1.e-10).astype(float)-(a< -1.e-10).astype(float))
def score(a):
    points=correct(a)
    return float(points.mean()) if len(points) else None
def report(x,idx,minutes,d,fs,model,label,days):
    y=pairs(x,idx,fs)
    gap=abs(y[:,0,:20]-y[:,1,:20])
    assert np.max(gap,initial=0)<1e-7
    m=margins(y,minutes,model)
    rev=margins(y[:,::-1,:],minutes,model)
    for k in m:assert np.array_equal(m[k],-rev[k])
    rec=dict(n=len(idx),old_max=float(gap.max(initial=0)),overall={k:score(v) for k,v in m.items()})
    rec["by_day"]=[dict(day=j,n=int((d==j).sum()),accuracy={k:score(v[d==j]) for k,v in m.items()}) for j in days]
    rec["usable"]=sum(r["n"]>=60 for r in rec["by_day"])>=6
    mat=np.column_stack([idx,minutes,d,gap.max(1),*m.values()])
    with Path("scores-"+label+".csv").open("w",encoding="ascii",newline="\n") as f:
        np.savetxt(f,mat,delimiter=",",fmt="%.16g",header="i,utc_min,day,max_old,"+",".join(m),comments="")
    return rec
def learn():
    fs=methods()
    t=train()
    idx=eligible(t,0,7200)
    assert len(idx)==465
    m=(idx+960)%1440
    y=pairs(t,idx,fs)
    model=fit(y,m)
    model["initial"]=report(t,idx,m,idx//1440,fs,model,"initial",range(5))
    print("Training",model["initial"]["overall"])
    print("Kept w2 indices",model["models"]["new"]["used"])
    save("frozen.json",model)
def outcomes():
    fs=methods()
    model=json.loads(Path("frozen.json").read_bytes())
    all_results={}
    for strict in [False,True]:
        vals={}
        for ym in MONTHS:
            x=archive(ym,strict)
            idx=eligible(x,480,480+8*1440)
            vals[ym]=report(x,idx,idx%1440,(idx-480)//1440+20,fs,model,ym+("-strict" if strict else ""),range(20,28))
            print(strict,ym,vals[ym]["n"],[vals[ym]["overall"][k] for k in list(groups())[:6]])
        enough=all(r["usable"] for r in vals.values())
        passed=enough and all(r["overall"]["new"]>=.60 for r in vals.values())
        versus=enough and all(r["overall"]["new"]>=r["overall"][k]+.05-1.e-12 for r in vals.values() for k in ("end","all_raw","areas"))
        all_results["strict" if strict else "standard"]=dict(periods=vals,enough=enough,readable=passed,better=versus)
    save("orientation.json",all_results)
if __name__=="__main__":
    if sys.argv[1:]==["learn"]:learn()
    elif sys.argv[1:]==["test"]:outcomes()
    else:raise ValueError("learn or test")
