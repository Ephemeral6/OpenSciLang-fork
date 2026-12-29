"""Independent extraction reader, scalar calculations and model fit for the four external periods.
Uses the same archived input numbers as the main test. No participant code is imported."""
from pathlib import Path
import json,numpy as np,hashlib
GROUPS=["202512","202603","202606","202609"]
def J(name):return json.loads(Path(name+".json").read_bytes())
def diff(x,y):
    assert x.shape==y.shape and np.array_equal(np.isnan(x),np.isnan(y))
    return float(np.nanmax(np.abs(x-y),initial=0))
def fields(ym,selection):
    s=Path(f"epn-{ym}.csv")
    files=J("extraction")
    assert hashlib.sha256(s.read_bytes()).hexdigest()==files["extracts"][ym]["digest"]
    val=np.genfromtxt(s,names=True,delimiter=",",dtype=None,encoding="ascii")
    assert np.array_equal(val["m"],np.arange(9*1440))
    good=np.ones(len(val),dtype=bool)
    raw=[]
    for station in ("19","18"):
        r=np.column_stack([val[col+station] for col in "EPN"]).astype("f4").astype("f8")
        mask=val["Q"+station]==0
        mask&=np.all(abs(r)<=1024.,axis=1)&np.any(r!=0.,axis=1)
        if selection!="standard":
            qf=val["F"+station].astype(np.int64)
            test=33554431 if selection=="strict" or ym=="202512" else 25165823
            mask&=(qf&test)==0
            for day in range(20,29):
                rec=next(v for v in files["files"] if "_g"+station+"_d"+ym+str(day) in v["file"])
                if selection=="native":assert rec["mask"]==test
                find=qf[(day-20)*1440:(day-19)*1440]
                assert np.count_nonzero(find&test==0)==rec[selection]
        good&=mask
        raw.append(r)
    return np.hstack(raw),good
def extract(x,good,lo,hi):
    idx=np.array([i for i in range(lo,hi,15) if all(good[i:i+15])])
    return idx,x[idx[:,None]+np.arange(15)]
def phasors(m):
    z=np.exp(1j*(m+7-960)*np.pi/720.)
    return np.column_stack([np.ones(len(m)),z.real,z.imag,(z*z).real,(z*z).imag])
def clock(x,b):
    i=x<4320
    basis=phasors(x[i]+960)[:,:3]
    hp=b[i][:,:,[1,4]]
    pars=np.linalg.solve(basis.T@basis,basis.T@hp.mean(1))
    return np.angle(pars[1]+1j*pars[2])*720/np.pi%1440
def lengths(x):return np.sqrt(np.sum(x*x,axis=-1))
def drawdown(u):
    out=np.zeros(len(u))
    for t in range(1,15):
        a=u[:,:t,0]-u[:,t:t+1,0]
        b=u[:,:t,1]-u[:,t:t+1,1]
        out+=np.maximum(0.,np.minimum(a,b).max(1))
    return out/15.
def score_parts(b):
    n=len(b)
    v=b.reshape(n,15,2,3)
    mag=lengths(v)
    u=v/mag[:,:,:,None]
    step=(u[:,1:]-u[:,:-1])*1000
    p,q=step[:,:-1],step[:,1:]
    triple=np.einsum("btsj,btsj->bts",np.cross(p,q),u[:,1:-1])
    e=lengths(step)**2
    curl=2*triple.sum(1)/(2*e.sum(1)-e[:,0]-e[:,-1]+.26)
    signed=curl[:,0]-curl[:,1]
    z=b[:,:,0::3]+1j*b[:,:,2::3]
    angles=np.abs(np.angle(z[:,:,0]*z[:,:,1].conj()))
    top=np.sort(angles,axis=1)[:,-3:].mean(1)
    swept=(np.log1p((4*triple)**2)/4).mean(1)
    stress=b[:,:,1::3]*b[:,:,2::3]
    ratio=stress.sum(2)/(800*np.pi)
    w=2.**np.arange(14,-1,-1)
    early=ratio@w/w.sum()
    dst=np.diff(stress,axis=1)
    c=np.where(dst[:,:,0]*dst[:,:,1]<0,np.abs(dst).min(2),0.)
    canceled=np.log1p(c.mean(1))
    new=np.column_stack([top,swept[:,0]-swept[:,1],signed,early,canceled,drawdown(mag)])
    vec=step.reshape(n,14,6)
    a=vec[:,:-1];d=vec[:,1:]
    area=[]
    for i in range(6):
        for j in range(i+1,6):
            power=(a[:,:,i]**2+a[:,:,j]**2+d[:,:,i]**2+d[:,:,j]**2).sum(1)
            area.append(2*(a[:,:,i]*d[:,:,j]-a[:,:,j]*d[:,:,i]).sum(1)/(power+.26))
    return dict(new=new,end=b[:,-1]-b[:,0],all_raw=b.reshape(n,90),areas=np.column_stack(area))
def design(b,minute):
    f=score_parts(b);g=score_parts(b[:,::-1])
    raw={}
    for k in f:raw[k]=(f[k]-g[k])*.5
    raw["new"][:,[0,1,4]]=0.
    assert np.max(abs(f["new"][:,[0,1,4]]-g["new"][:,[0,1,4]]))<1.e-9
    raw["old"]=np.empty((len(b),0))
    raw["no_clock"]=raw["new"]
    for j in range(6):
        raw["solo"+str(j+1)]=raw["new"][:,j:j+1]
        raw["omit"+str(j+1)]=np.delete(raw["new"],j,axis=1)
    return raw,phasors(minute)
def train(base,minutes):
    raw,z=design(base,minutes)
    models={}
    max_delta=0.
    committed=J("frozen")["models"]
    for name,d in raw.items():
        q=np.linalg.norm(d,axis=0)/np.sqrt(len(d))
        keep=np.flatnonzero(q>1.e-12)
        if len(keep)==0:
            assert not committed[name]["beta"]
            models[name]=None
            continue
        h=1 if name=="no_clock" else 5
        u=(z[:,:h,None]*(d[:,keep]/q[keep])[:,None]).reshape(len(z),-1)
        # Include both orders explicitly and use the augmented least-squares form.
        mat=np.vstack([u,-u,np.eye(u.shape[1])*np.sqrt(.1*len(z))])
        target=np.repeat([1.,-1.,0.],[len(z),len(z),u.shape[1]])
        coef=np.linalg.lstsq(mat,target,rcond=None)[0]
        ref=np.asarray(committed[name]["beta"])
        assert coef.shape==ref.shape,(name,coef.shape,ref.shape)
        max_delta=max(max_delta,diff(coef,ref))
        models[name]=(coef.reshape(h,len(keep)),keep,q[keep])
    assert max_delta<1e-8,max_delta
    return models,max_delta
def run_scores(b,m,models):
    raw,z=design(b,m)
    out={}
    for name,d in raw.items():
        if models[name] is None:out[name]=np.zeros(len(b));continue
        coef,keep,q=models[name]
        gain=z[:,:coef.shape[0]]@coef
        out[name]=np.sum(gain*(d[:,keep]/q),1)
    return out
def extreme(z):
    def g(u,v):
        a=abs(np.angle(u*v.conj()))
        return np.partition(a,12,axis=1)[:,12:].mean(1)-a.mean(1)
    c=(z/abs(z)).mean(axis=1,keepdims=True)
    both=g(z[:,:,0],z[:,:,1])
    left=g(z[:,:,0],c[:,:,1])
    right=g(c[:,:,0],z[:,:,1])
    return both,(both+right-left)/2.
def adjacency(u):
    # Multiply complex rotations step by step after projection onto the tangent plane.
    step=np.diff(u,axis=1)*1000.
    m=u[:,1:-1]
    def tangent(v):return v-np.sum(m*v,axis=-1,keepdims=True)*m
    p,q=tangent(step[:,:-1]),tangent(step[:,1:])
    z=np.sum(p*q,axis=-1)+1j*np.sum(np.cross(p,q)*m,axis=-1)
    assert np.min(abs(z))>0
    phases=np.concatenate([np.ones_like(z[:,:1]),np.cumprod(z/abs(z),axis=1)],axis=1)
    amp=lengths(np.cross(u[:,:-1],u[:,1:]))*1000.
    total=np.zeros((2,len(u),2));neighbor=np.zeros_like(total)
    for i in range(13):
        for j in range(i+1,14):
            unit=phases[:,j]*phases[:,i].conj()
            t=4*amp[:,i]*amp[:,j]
            h=.5*(np.log(np.hypot(1.,t*unit.imag))-np.log(.5+.5*np.sqrt(1+t*t)))
            total+=np.array([h,unit.real])
            if j==i+1:neighbor+=np.array([h,unit.real])
    return np.hstack(list(neighbor/13.-total/91.))
def diagnostics(b,i,x,valid,peaks):
    n=len(i)
    v=b.reshape(n,15,2,3)
    z=v[:,:,:,0]+1j*v[:,:,:,2]
    fixed=np.mean(z,axis=1,keepdims=True)
    length=abs(fixed)
    alt=z+fixed*(length.mean(axis=2,keepdims=True)/length-1.)
    mag=lengths(v)
    aff=np.column_stack([np.ones(15),np.arange(15.)])
    proj=np.eye(15)-aff@np.linalg.pinv(aff)
    det=proj@mag
    assert np.min(length)>1.e-10
    feat=score_parts(b)["new"]
    tail=(i[:,None]+7-960-peaks[None,:])%1440
    active=((tail>=1080)&(tail<1440)).astype(int)
    w=active[:,0]-active[:,1]
    def stress(g):return (g[...,1]*g[...,2]+g[...,4]*g[...,5])/(800*np.pi)
    idx=i[:,None]+np.arange(-35,-5)
    prev=np.mean(abs(np.diff(stress(x[idx]),axis=1)),axis=1)
    prev[~valid[idx].all(1)]=np.nan
    T=stress(b)
    weights=2.**np.arange(15)
    weights=weights/weights.sum()
    delta=T@(weights-weights[::-1])
    V=np.sum((np.diff(T,axis=1)*np.cumsum(weights-weights[::-1])[:-1])**2,axis=1)
    ratio=delta**2/V
    ds=np.diff(b[:,:,1::3]*b[:,:,2::3],axis=1)
    mass=abs(ds).min(axis=2).sum(1)
    loss=(abs(ds).sum(2)-abs(ds.sum(2))).sum(1)
    opposition=loss/mass-1
    return np.column_stack([i,i%1440,(i-480)//1440+20,*extreme(z),*extreme(alt),
                 adjacency(v/mag[:,:,:,None]),w,feat[:,2],prev,ratio,opposition,
                 feat[:,5],drawdown(mag[:,::-1]),drawdown(det),drawdown(det[:,::-1])])
def verify():
    raw=np.loadtxt("train.csv",skiprows=1,delimiter=",")
    idx,b=extract(raw[:,:6],raw[:,6:].all(1),0,7200)
    assert len(idx)==465
    models,change=train(b,(idx+960)%1440)
    peak=clock(idx,b)
    ref=J("orientation");native=J("native")
    out=dict(coefficients=change,peaks=peak.tolist(),groups={})
    for ym in GROUPS:
        for selection in ("standard","strict","native"):
            x,good=fields(ym,selection)
            i,b=extract(x,good,480,12000)
            label=ym+("-"+selection if selection!="standard" else "")
            record=native[ym]["direction"] if selection=="native" else ref[selection]["periods"][ym]
            assert record["n"]==len(i)
            table=np.genfromtxt("scores-"+label+".csv",names=True,delimiter=",")
            assert np.array_equal(table["i"],i)
            pred=run_scores(b,i%1440,models)
            err=0.
            for k,margin in pred.items():
                err=max(err,diff(margin,table[k]))
                points=.5+np.where(np.abs(margin)>1.e-10,np.sign(margin)*.5,0.)
                assert abs(points.mean()-record["overall"][k])<1e-12
                for d in record["by_day"]:
                    use=(i-480)//1440+20==d["day"]
                    assert d["n"]==use.sum()>0 and abs(points[use].mean()-d["accuracy"][k])<1e-12
            assert err<1e-7
            metrics=np.loadtxt("metrics-"+label+".csv",skiprows=1,delimiter=",")
            alt=diagnostics(b,i,x,good,peak)
            errors=[diff(v,w) for v,w in zip(alt.T,metrics.T)]
            assert max(errors)<1e-7,(label,errors)
            out["groups"][label]=dict(n=len(i),columns=len(pred),max_margin_error=err,metric_errors=errors)
            print(label,len(i),err,max(errors),flush=True)
    print("Coefficient error",change,"peak phases",peak)
    Path("independent.json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")
if __name__=="__main__":verify()
