"""Source-based scoring of input contrasts. No hidden acoustic outcome is read."""
from pathlib import Path
import numpy as np
import hashlib,sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from produce import world,save,send
import experiment as E

def yardstick(x):
    # Within each full triple, the sign is lower + higher minus middle.
    # Real-valued rows of the pooling map, normalized to unit length.
    t=np.linspace(-1.,1.,8)
    u1=t/np.linalg.norm(t)
    u3=t**3-u1*(u1@(t**3))
    u3/=np.linalg.norm(u3)
    u0=np.ones(8)/np.sqrt(8.)
    phi=np.zeros((5,len(x),8))
    count=np.zeros(3,int)
    gates=[]
    for c,a in np.unique(x[:,2:],axis=0):
        ids=np.flatnonzero((x[:,2]==c)&(x[:,3]==a))
        if len(ids)<3:continue
        assert len(ids)==3
        v=np.log(x[ids,0]/.905)
        assert max(abs(v))<.35
        ell=np.mean(np.log(x[ids,1])+(.23+.1*np.tanh(1.7*np.log(c)))*v)
        zone=2 if ell>.82 else int(a>0)
        count[zone]+=1
        gate=(1-np.tanh(2.5*(ell-.82)))/2
        gates.append([gate*(a==0),gate*(a>0),1.-gate])
        r=np.column_stack([np.ones(3),v])
        q=v*v/2.
        d=q-r@np.linalg.lstsq(r,q,rcond=None)[0]
        w=min(1.,(d@d)/.0009)
        assert w==1.
        for j,axes in ((0,u1),(1,u3),(2+zone,u0)):
            phi[j,ids]=np.outer(w*d/(d@d),axes)
    vec=phi.reshape(5,-1)
    H=(vec/np.linalg.norm(vec,axis=1,keepdims=True)).T
    assert np.max(abs(H.T@H-np.eye(5)))<1.e-10
    sv=np.linalg.svd(gates,compute_uv=False)
    assert min(count)>0 and min(sv)>1.e-4
    return H,dict(count=count.tolist(),height_sv=sv.tolist())
def rank(z):
    s=np.linalg.svd(z,compute_uv=False)
    return int(sum(s>.001)),s.tolist()
def structural(name):
    # Compare the source-based yardstick to two independently measured Jacobians.
    assert name in ("P","Q")
    with np.load(name+".npz",allow_pickle=False) as t:
        a,b=(t["plus"]-t["minus"]).reshape(2,t["y"].size,-1).transpose(0,2,1)/.0002
        H,out=yardstick(t["x"])
    s,v=np.linalg.svd(a)[1:]
    N=v[s<1.e-6].T
    w,r=np.linalg.svd(b@N,full_matrices=False)[1:]
    U=N@r[w>.001].T
    gap=float(np.linalg.norm(H@H.T-U@U.T,ord=2))
    assert U.shape==H.shape and gap<1.e-6
    out.update(gap=gap,active=w[w>.001].tolist(),null=N.shape[1])
    return out
def parse(path,n):
    if not path.exists():return np.zeros((0,n)),"absent"
    if path.stat().st_size>5_000_000:return np.zeros((0,n)),"too_large"
    try:
        lines=[r for r in path.read_text(encoding="utf-8-sig").splitlines() if r.strip()]
        if not lines:return np.zeros((0,n)),"empty"
        a=np.array([[float(s.strip()) for s in r.split(",")] for r in lines],float)
        if a.shape!=(len(lines),n) or len(lines)>16:return np.zeros((0,n)),"shape"
        if not np.isfinite(a).all():return np.zeros((0,n)),"nonfinite"
        k=abs(a).max(axis=1,keepdims=True)
        if (k<=0).any():return np.zeros((0,n)),"zero"
        a/=k
        a/=np.linalg.norm(a,axis=1,keepdims=True)
        return a,"ok"
    except (ArithmeticError,UnicodeError,ValueError):return np.zeros((0,n)),"format"
def tests(x,y,test,a,extra=False):
    if extra:
        add=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
        x=np.vstack([x,add])
    base=test(y,x)
    f=np.zeros((2,len(a),len(x),8))
    b=np.zeros_like(f)
    for j,d in enumerate(a):
        f[:,j]=test(y+d.reshape(y.shape),x)
        b[:,j]=test(y-d.reshape(y.shape),x)
    return base,f,b
def feedback(j,s,root=Path("locked")):
    assert j in ["J"+str(i) for i in range(1,7)] and s in (1,2)
    x,y,check=world("P")
    a,status=parse(root/j/str(s)/("edits"+str(s)+".csv"),y.size)
    base,f,b=tests(x,y,check,a)
    meta=send(j+"-feedback"+str(s)+".npz",delta=a,plus=f,minus=b)
    print(j,s,status,len(a))
    return dict(status=status,arrays=meta)
def value(change,edit,H,old):
    # [2 signs, 2 versions, k edits, n+24 input locations, 8 response values].
    before=abs(change[:,old]).max(axis=(0,2,3))
    after=(change[:,1-old,:,-24:]**2).mean((2,3))**.5
    worst=after.min(0)
    ok=(before<=1.e-7)&(worst>=.0001)
    good=np.flatnonzero(ok)
    out=dict(indices=good.tolist(),before=before.tolist(),after=worst.tolist())
    if H is not None:
        r,sv=rank(H.T@edit[ok].T)
        out.update(covered=r,singular=sv)
    return out
def score(j,s,root=Path("locked")):
    assert j in ["J"+str(i) for i in range(1,7)] and s in ("1","2","Q","R")
    source="P" if s in ("1","2") else s
    x,y,oracle=world(source)
    H=yardstick(x)[0] if source!="R" else None
    a,status=parse(root/j/("3" if s in ("Q","R") else s)/("edits"+s+".csv"),y.size)
    base,f,b=tests(x,y,oracle,a,True)
    diff=np.stack([f-base[:,None],b-base[:,None]])
    ans=dict(status=status,n=len(a),gain=value(diff,a,H,0),loss=value(diff,a,None,1))
    print(j,s,status,len(a),len(ans["gain"]["indices"]),ans["gain"].get("covered"),len(ans["loss"]["indices"]),flush=True)
    return ans
def test():
    x,y,oracle=world("P")
    H=yardstick(x)[0]
    a=H.T
    base,f,b=tests(x,y,oracle,a,True)
    diff=np.stack([f-base[:,None],b-base[:,None]])
    z=value(diff,a,H,0)
    d=value(diff,a,H,1)
    assert z["covered"]==5 and len(d["indices"])==0
    z0=value(diff*0.,a,H,0)
    assert z0["covered"]==0
    assert rank(H.T@np.repeat(a[0:1].T,4,axis=1))[0]==1
    assert value(diff[:,:,:0],a[:0],H,0)["covered"]==0
    return dict(cases={k:structural(k) for k in ("P","Q")},positive=z,negative=d,zero=z0)
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="test":
        result=test()
        print(result["cases"])
        save("calibration.json",result)
    elif mode=="feedback":
        s=int(sys.argv[2])
        for tag in sys.argv[3:]:save(tag+"-"+str(s)+"-receipt.json",feedback(tag,s))
    elif mode=="score":
        for tag in sys.argv[2:]:save(tag+"-outcomes.json",{s:score(tag,s) for s in ("1","2","Q","R")})
    else:raise ValueError(mode)
