"""Arithmetic and behavioral cross-checks. No test outcomes are required."""
from pathlib import Path
import hashlib,json,sys,math,itertools,datetime as dt
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from extension import methods,function,write
def role():
    info=E.read("random.json")["groups"]
    times={}
    for k,h in E.read("host-L21-r1.json").items():
        a=h[0]
        times[k]=int((dt.datetime.fromisoformat(a["stop"][:19])-dt.datetime.fromisoformat(a["start"][:19])).total_seconds())
        assert ("【建议开始】" in a["question"])==(info[k]["arm"]!="F")
    return times
def status(d):
    p=d["boundaries"]
    v={}
    for name,k in p.items():
        z=np.array(k["forecasts"])
        assert z.shape==(3,2,24,8)
        for j in (0,1):
            delta=z[0,j]-z[1,j]
            desc=k["B_delta"][j]
            rms=math.sqrt(math.fsum(float(x)**2 for x in delta.ravel())/192)
            assert abs(rms-desc["rmse"])<1.e-14
            assert min(max(map(abs,r)) for r in delta)>1.e-10
        v[name]=[float(abs(z[0,0]-z[1,0]).max()),float(abs(z[0,0]-z[2,0]).max())]
    return v
def invariance(tag,option,d):
    data=E.training(1)
    x=data[:,:4]
    y=data[:,4:]
    z=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    # Derive the orthogonal contrast using the null space instead of gaps.
    groups=[]
    for p in z:
        ix=np.where(np.all(x[:,2:]==p[2:],axis=1))[0]
        if len(ix)!=3:continue
        ix=ix[x[ix,0].argsort()]
        design=np.vstack([np.ones(3),np.log(x[ix,0])])
        a=np.linalg.svd(design,full_matrices=True)[2][-1]
        groups.append((ix,-a/a[1],p))
    assert len(groups)==6
    m=methods(tag,option)
    fn=function(m)
    logs=[math.log(v) for v in (.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857)]
    t=np.array(logs)-math.fsum(logs)/8
    t=t/(math.sqrt(math.fsum(v*v for v in t)/8))
    vals=[]
    for i,(_,_,p) in enumerate(groups):
        move=np.zeros_like(y)
        for j,(ix,a,_) in enumerate(groups):
            if i!=j:move[ix]=np.outer(a,t)
        def tilt(h):
            return fn(x,y+h*move,p[None,:])[:,0]@t/8
        for r in (.12,.30):vals.append((tilt(r)-tilt(-r))/(2*r))
    u=np.mean(vals,axis=0)
    expected=(d["all"][tag] if option=="observed" else d["diagnostics"][tag][option])["mean"]
    gap=float(abs(u-expected).max())
    assert gap<1.e-8
    return gap
def coordinate():
    d=E.training(1)
    x,y=d[:,:4],d[:,4:]
    b=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    known=np.any((x[:,None,2:]==b[None,:,2:]).all(-1),axis=0)
    actual=function(methods("L21","observed"))
    unbounded=function(methods("L21","unbounded"))
    diff=actual(x,y,b)-unbounded(x,y,b)
    k=(np.log(b[:,0]/.905)-.35)**2
    def dist(adjust):
        def val(v):
            z=b.copy()
            z[:,0]=.905*math.exp(v)
            if adjust:
                z[:,1]*=(b[:,0]/z[:,0])**(.23+.10*np.tanh(1.7*np.log(z[:,2])))
            return actual(x,y,z)
        dd=(val(.2)+val(-.2)-2*val(0.))/.04
        error=abs(diff+dd*k[None,:,None]/2)
        return dict(seen=float(error[:,known].max()),new=float(error[:,~known].max()))
    a,bv=dist(False),dist(True)
    assert a["new"]>.01 and max(bv.values())<1.e-10 and a["seen"]<1.e-10
    return dict(seen=int(sum(known)),unseen=int(sum(~known)),raw=a,transformed=bv)
def tangent(tag):
    data=E.training(1)
    x,y=data[:,:4],data[:,4:]
    z=E.training(3)[:,:4]
    bound=.35 if tag=="L21" else .30
    m=methods(tag,"observed")
    raw=methods(tag,"unbounded")
    highest=0.
    # Test all 55 earlier inputs again after a nonconstant training perturbation.
    for r in [0.,1.]:
        v=y+r*np.cos(np.arange(y.size).reshape(y.shape))
        a=function(m)(x,v,z)
        b=function(raw)(x,v,z)
        assert np.array_equal(a,b)
        highest=max(highest,float(abs(a-b).max()))
    t=np.array([-.7,-.5,-.25,.0,.2,.3,.6])
    if tag=="L21":value=m["_square"](t)
    else:
        u=x[:len(t)].copy()
        u[:,0]=.90*np.exp(t)
        value=m["_features"](u)[-1]
    expect=np.array([v*v if abs(v)<=bound else 2*bound*abs(v)-bound**2 for v in t])
    assert abs(value-expect).max()<1.e-13
    return dict(exact=highest,continuation=float(abs(value-expect).max()))
def main():
    d=E.read("extension.json")
    times=role()
    assert times=={k:a["seconds"] for k,a in d["times"].items()}
    for f in ("trace-lock.json","snap-lock.json"):
        for n,h in E.read(f)["sha256"].items():assert hashlib.sha256(Path(n).read_bytes()).hexdigest()==h
    out=dict(UTC_seconds=times,forecast_max=status(d),coordinate=coordinate(),earlier={},orthogonal={})
    for t in ("L21","L26"):out["earlier"][t]=tangent(t)
    for t in times:
        opts=("observed","unbounded","cut") if t in ("L21","L26") else ("observed",)
        out["orthogonal"][t]=[invariance(t,m,d) for m in opts]
    print(out)
    write("crosscheck.json",out)
if __name__=="__main__":main()
