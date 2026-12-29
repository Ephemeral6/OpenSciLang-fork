"""Directed changes in airfoil spectra. Run 'development' first.
'fourth' is reserved until all submissions close. No A or C response is used."""
from pathlib import Path
import json,itertools,sys,math
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
F=np.log(np.array([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857]))
F-=F.mean()
def dump(path,v):
    b=(json.dumps(v,allow_nan=False,indent=1)+"\n").encode("ascii")
    p=Path(path)
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b
def groups(fourth=False):
    t=E.training(3)
    if fourth:t=np.vstack([t,E.panel("B")])
    labels=[]
    order=[]
    for j in np.unique(t[:,2:4],axis=0):
        take=np.flatnonzero((t[:,2:4]==j).all(1))
        if len(take)!=3+int(fourth):continue
        i=take[np.argsort(t[take,0])]
        assert len(np.unique(t[i,0]))==len(i)
        labels.append(j)
        order.append(i)
    idx=np.array(order)
    assert idx.shape==((14,4) if fourth else (15,3))
    x=t[idx]
    return np.array(labels),idx,x
def demean(x):
    return x-x.mean(-1,keepdims=True)
def remove_tilt(x):
    return x-(x@F)[:,None]*F/(F@F)
def cross(a,b,k=1):
    return a[:,:-k]*b[:,k:]-b[:,:-k]*a[:,k:]
def stat(a,b,k=1):
    return cross(a,b,k).sum(1)
def shifted(a,b):
    # Moving a toward higher frequencies puts a[j-1] against b[j].
    f=a[:,:-2]-b[:,1:-1];c=a[:,1:-1]-b[:,1:-1];r=a[:,2:]-b[:,1:-1]
    sf,sc,sr=[np.mean(demean(v)**2,axis=1) for v in (f,c,r)]
    z=np.zeros((len(a),1))
    paddedF=np.c_[z,a]-np.c_[b,z]
    paddedR=np.c_[a,z]-np.c_[z,b]
    full=(paddedR**2-paddedF**2).sum(1)
    # Excluded three differences per direction, with a different alignment on each side.
    edge=(paddedR[:,[0,1,8]]**2-paddedF[:,[0,7,8]]**2).sum(1)
    center=6*(r.mean(1)**2-f.mean(1)**2)
    residual=float(max(np.max(abs(full-2*stat(a,b))),np.max(abs((full-edge-center)-6*(sr-sf)))))
    assert residual<1.e-9
    return dict(rmse=[float(np.sqrt(u.mean())) for u in (sf,sc,sr)],
                winners=[int(sum(sf<sc)),int(sum(sf<sr))],
                uncentered=[float(np.sqrt((v*v).mean())) for v in (f,c,r)],
                error_table=np.stack([sf,sc,sr],1).tolist(),
                decomposition=np.stack([full,edge,center,6*(sr-sf)],1).tolist(),residual=residual)
def summary(a,b,k=1):
    columns=cross(a,b,k)
    z=columns.sum(1)
    denom=np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1)
    assert np.min(denom)>1.e-12
    d=z/denom
    return dict(total=float(z.sum()),n=len(z),positive=int(sum(z>0)),negative=int(sum(z<0)),
                near=int(sum(abs(z)<1.e-10)),min_norm_product=float(min(denom)),
                mean_normalized=float(d.mean()),normalized=d.tolist(),values=z.tolist(),
                by_band=columns.sum(0).tolist())
def centered(a):
    return a-a.mean(axis=0)
def basic(a,b):
    return dict(original=summary(a,b),common_removed=summary(centered(a),centered(b)))
def omit(a,b,mask):
    return {key:[g["positive"],g["negative"],g["n"],g["total"],g["mean_normalized"]]
                  for key,g in basic(a[mask],b[mask]).items()}
def audit(a,b,labels):
    s=basic(a,b)
    s["tilt_removed"]=summary(remove_tilt(a),remove_tilt(b))
    s["other_lags"]={}
    for k in (2,3):
        s["other_lags"][str(k)]=[summary(a,b,k),summary(centered(a),centered(b),k)]
    s["drop_one"]=[omit(a,b,np.arange(len(a))!=i) for i in range(len(a))]
    s["drop_chord"]={str(v):omit(a,b,labels[:,0]!=v) for v in np.unique(labels[:,0])}
    s["shift"]=shifted(a,b)
    return s
def rates(y,u):
    diff=np.diff(np.log(u),axis=1)
    assert (diff>0).all()
    return demean(np.diff(y,axis=1)/diff[:,:,None])
def permutations(a,b,k=1):
    assert len(a)==len(b)==7
    j=np.stack([stat(a,b[np.full(7,i)],k) for i in range(7)],axis=1)
    v=np.array([sum(j[h,i] for h,i in enumerate(p)) for p in itertools.permutations(range(7))])
    return dict(total=float(v[0]),avg=float(v.mean()),tail=int(sum(v>=v[0]-1.e-10)),size=len(v))
def derivative(a,width):
    # Local linear Gaussian regression, independently solved at each band.
    out=[]
    for t in F:
        d=F-t
        w=np.exp(-.5*(d/width)**2)
        normed=d-w@d/w.sum()
        out.append((a@(normed*w))/(normed@(w*normed)))
    return demean(np.stack(out,axis=1))
def linearized(y,u,width):
    t=np.log(u)
    p,h=rates(y,u).transpose(1,0,2)
    def report(e,d):
        err=[np.mean((e+v*d)**2,axis=1) for v in (0,-1,1)]
        return dict(rmse=[float(np.sqrt(q.mean())) for q in err],
                    improves=int(sum(err[1]<err[0])),
                    per_group=np.sqrt(np.stack(err,axis=1)).tolist())
    ds=(t[:,2]-t[:,1])[:,None]
    dt=(t[:,2]-t[:,0])[:,None]/2
    err=(p-h)*ds
    raw=y[:,1]
    return dict(rates=report(err,derivative(p,width)*dt*ds),
                curves=report(demean(raw-y[:,2]),derivative(raw,width)*ds))
def choose(m,lab,idx,t):
    a=t[m]
    y=a[:,:,4:];u=a[:,:,0]
    v=rates(y,u)
    p,q=v[:,0],v[:,1]
    result=audit(p,q,lab[m])
    result["linearized"]={str(b):linearized(y,u,b) for b in [.17,.23,.30]}
    result.update(rows=idx[m].tolist(),conditions=lab[m].tolist())
    return result
def dev():
    lab,idx,t=groups()
    early=idx.max(1)<43
    extra=idx.max(1)<49
    assert [int(sum(early)),int(sum(extra)),len(idx)]==[7,11,15]
    masks={"original":early,"additional":~early,"first_new":extra&~early,"last_new":~extra,"all":early|~early}
    result={k:choose(m,lab,idx,t) for k,m in masks.items()}
    p,q=rates(t[early,:,4:],t[early,:,0]).transpose(1,0,2)
    result["permutation"]=dict(raw=permutations(p,q),tilt_removed=permutations(remove_tilt(p),remove_tilt(q)),lag3=permutations(p,q,3))
    print(result["permutation"])
    for k in masks:
        v=result[k]
        print(k,[(a["positive"],round(a["total"],6)) for a in (v["original"],v["common_removed"])],v["shift"]["rmse"])
        print(v["linearized"]["0.23"]["rates"]["rmse"],v["linearized"]["0.23"]["curves"]["rmse"])
    dump("directions-dev.json",result)
def fourth():
    lab,idx,t=groups(True)
    m=rates(t[:,:,4:],t[:,:,0])
    d=np.diff(np.log(t[:,:,0]),axis=1)
    a,b,c=m.transpose(1,0,2)
    z={"rows":idx.tolist(),"labels":lab.tolist()}
    for name,r,s in (("UV",a,b),("VW",b,c),("UW",a,c)):
        z[name]=audit(r,s,lab)
        print(name,[(k,z[name][k]["positive"],round(z[name][k]["total"],6)) for k in ("original","common_removed")],z[name]["shift"]["rmse"])
    # Same unnormalized areas recovered by omitting one of four rows.
    raw=m*d[:,:,None]
    fa,fb,fc=raw.transpose(1,0,2)
    uv=stat(fa,fb)
    vw=stat(fb,fc)
    uw=stat(fa,fc)
    t124=stat(fa,fb+fc)
    t134=stat(fa+fb,fc)
    z["identity_max"]=float(max(np.max(abs(t124-uv-uw)),np.max(abs(t134-vw-uw))))
    assert z["identity_max"]<1.e-10
    def check(s):
        return all(z["UW"][k]["positive" if s==1 else "negative"]>=10 and z["UW"][k]["total"]*s>0 for k in ("original","common_removed"))
    def win(k):
        f,h,r=z[k]["shift"]["rmse"]
        return h>0 and r>0 and f<=.9*h and f<=.9*r
    z["primary"]=dict(forward=check(1),backward=check(-1),useful=win("UW") and win("VW"))
    print(z["primary"])
    dump("directions-fourth.json",z)
def controls():
    x=np.arange(8.)
    a=np.array([[0.,1.,0.,0.,0.,0.,0.,0.]])
    b=np.array([[0.,0.,1.,0.,0.,0.,0.,0.]])
    assert stat(a,b)[0]==1. and stat(b,a)[0]==-1. and stat(a,a)[0]==0.
    p=np.sin(np.arange(80.).reshape(10,8))
    q=np.cos(2.1*np.arange(80.).reshape(10,8))
    r=shifted(p,q)
    assert r["residual"]<1.e-10
    # Positive J yet a worse forward error than the unshifted baseline.
    u=demean(a)
    v=demean(.975*a+.025*b)
    assert stat(u,v)[0]>0. and shifted(u,v)["rmse"][0]>shifted(u,v)["rmse"][1]
    # Exact same J after changing shared measurement alone is NOT required.
    # The self product cancels but two mixed terms can affect the statistic.
    assert abs(stat(p+q,q-p)-2*stat(p,q)).max()<1.e-11
    print("Controls passed")
if __name__=="__main__":
    controls()
    if sys.argv[1:]==["development"]:dev()
    elif sys.argv[1:]==["fourth"]:fourth()
    elif sys.argv[1:]!=["test"]:raise ValueError("development, fourth or test")
