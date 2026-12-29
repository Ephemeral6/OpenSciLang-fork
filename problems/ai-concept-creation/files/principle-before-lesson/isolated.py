"""Post-diagnostic inspection of the first R6 predictor, before any feedback.
No A/B/C response is used. Reconstruct one coefficient and remove just its shared term."""
import json
from pathlib import Path
import numpy as np
import experiment as E
from response import T
B=.5*np.cos(np.pi*np.arange(.5,8.,1.)/8)
assert abs(np.linalg.norm(B)-1)<1e-13

def inputs(x):
    a,b,c,d=x.T
    u=np.log(a)+.13
    r,h=np.log(b),np.log(c)
    return u,r,h,r+.55*h-.65*u

def matern2(a,b):
    q=np.sqrt(3*np.sum((a[:,None]-b[None,:])**2,axis=-1))
    return np.exp(-q)*(1.+q)

def gram(x,y):
    u,r,h,w=inputs(x)
    v,s,j,z=inputs(y)
    def m(*ab):
        return matern2(np.column_stack([a/d for a,b,d in ab]),np.column_stack([b/d for a,b,d in ab]))
    k=1.+.2*m((h,j,.25))+.1*m((w,z,1.2))
    k+=.4*np.outer(u,v)*m((r,s,.75),(h,j,1.4))+m((r,s,.9),(h,j,.4))
    k+=1.5*np.outer(np.clip(w-.2,-1.8,0.),np.clip(z-.2,-1.8,0.))
    k+=2.*np.outer(np.tanh(1.2*(w+.6)),np.tanh(1.2*(z+.6)))
    return k

def term(x):
    return np.sqrt(1.5)*inputs(x)[0]**2

def predictor(x,y,z):
    g=gram(x,x)+.02*np.eye(len(x))
    k=gram(z,x)
    b=term(x)
    d=term(z)
    invb=np.linalg.solve(g,b)
    w=k@np.linalg.solve(g,np.eye(len(x)))
    update=np.outer(d-k@invb,invb)/(1+b@invb)
    whole=(k+np.outer(d,b)) @ np.linalg.solve(g+np.outer(b,b),np.eye(len(x)))
    diff=float(np.max(np.abs(whole-w-update)))
    assert diff<1e-10
    return whole,w,diff

def original(x,y,z,remove):
    # The first submitted prediction procedure is not edited on disk.
    ns=E.get_code("R6_model1.py")
    if remove:
        gram0=ns["_kernels"]
        def revised(p,q,L,H):
            level,tilt,bend,fine=gram0(p,q,L,H)
            return level,tilt-1.5*np.outer(p[0],q[0])**2,bend,fine
        ns["_kernels"]=revised
    return E.responses(ns["build"](x.copy(),y.copy())[0],z)

def rows(x,y):
    u=inputs(x)[0]
    arr=[]
    for pair in np.unique(x[:,2:],axis=0):
        idx=np.where((x[:,2:]==pair).all(axis=1))[0]
        if len(idx)!=3:continue
        idx=idx[np.argsort(u[idx])]
        slopes=np.diff(y[idx]@B)/np.diff(u[idx])
        arr.append(dict(rows=idx.tolist(),slopes=slopes.tolist(),difference=float(slopes[1]-slopes[0])))
    return arr

def diagnose(train_stage):
    d=E.training(train_stage)
    x=d[:,:4]
    y=d[:,4:]
    b=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    groups=rows(x,y)
    eligible=[]
    query=[]
    for entry in groups:
        k=x[entry["rows"][0],2:]
        s=b[(b[:,2:]==k).all(axis=1)]
        if len(s)==1:
            eligible.append(entry["rows"])
            query.append(s[0])
    ix=np.array(eligible)
    q=np.array(query)
    u=inputs(x)[0][ix]
    a=(u[:,2]-u[:,1])/(u[:,2]-u[:,0])
    c=np.column_stack((a,-np.ones(len(a)),1-a))
    Z=np.zeros((len(x),len(q)))
    for j in range(len(q)):
        col=np.zeros(len(x))
        col[ix]=c
        col[ix[j]]=0
        Z[:,j]=col
    full,deleted,formula=predictor(x,y,q)
    out=dict(stage=train_stage,n=len(x),fit_groups=groups,probes=len(q),formula_max_abs=formula)
    f=np.array([original(x,y,q,m) for m in (False,True)])
    coef=np.array([w@(y@B) for w in (full,deleted)])
    err=float(np.max(abs(f@B-coef)))
    assert err<1e-9
    out["rebuild_max_abs"]=err
    for remove,w in enumerate((full,deleted)):
        values=np.diag(w@Z)*(T@B)**2/8
        out["deleted" if remove else "full"]=dict(mean=float(values.mean()),responses=values.tolist())
    # All other modes should cancel in the difference using direct refits.
    actual=[]
    for j in range(len(q)):
        probe=Z[:,j,None]*T
        for radius in (.12,.30):
            plus,minus=[np.array([original(x,y+k*probe,q[j:j+1],bool(m)) for m in (0,1)]) for k in (radius,-radius)]
            actual.append(((plus-minus)@T)[:,0]/(16*radius))
    actual=np.array(actual)
    measured=actual[:,0]-actual[:,1]
    expected=np.repeat(np.array(out["full"]["responses"])-out["deleted"]["responses"],2)
    out["direct_max_abs"]=float(np.max(abs(measured-expected)))
    assert out["direct_max_abs"]<1e-9
    out["direct_means"]=actual.mean(0).tolist()
    out["direct_all"]=actual.tolist()
    out["direct_difference"]=float(measured.mean())
    out["predicted_difference"]=float(expected.mean())
    return out

def development():
    d=E.training(1)
    x,y=d[:,:4],d[:,4:]
    out={}
    for mode in ("v1","v2"):
        v=E.panel(mode)
        z,t=v[:,:4],v[:,4:]
        full,deleted,e=predictor(x,y,z)
        f=np.array([original(x,y,z,m) for m in (False,True)])
        coef=np.array([w@(y@B) for w in (full,deleted)])
        assert np.max(abs(f@B-coef))<1.e-9
        delta=coef[0]-coef[1]
        assert np.max(abs(f[0]-f[1]-np.outer(delta,B)))<1.e-9
        mse=((f-t)**2).mean(axis=(1,2))
        target=((coef-t@B)**2).mean(1)
        np.testing.assert_allclose(8*(mse[0]-mse[1]),target[0]-target[1],atol=1.e-11)
        out[mode]=dict(mse=mse.tolist(),mode_mse=target.tolist(),delta=delta.tolist(),
                measured=(t@B).tolist(),pred=coef.tolist(),n=len(t),
                wins=int((abs(coef[0]-t@B)<abs(coef[1]-t@B)).sum()))
    return out

if __name__=="__main__":
    o=dict(initial=diagnose(1),refit=diagnose(3),development=development())
    Path("isolated.json").write_text(json.dumps(o,indent=1,allow_nan=False)+"\n",encoding="ascii")
    for key in ("initial","refit"):
        d=o[key]
        print(key,d["n"],len(d["fit_groups"]),sum(g["difference"]<0 for g in d["fit_groups"]),
              d["probes"],d["formula_max_abs"],d["rebuild_max_abs"],d["full"]["mean"],d["deleted"]["mean"])
    for k,s in o["development"].items():
        print(k,s["mse"],s["mode_mse"],s["wins"],s["n"])
