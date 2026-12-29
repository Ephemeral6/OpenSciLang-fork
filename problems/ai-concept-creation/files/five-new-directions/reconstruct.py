"""Source-aware checks for L21. These are outside the formula-free detector."""
from pathlib import Path
import sys,math,hashlib,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
import directions as T
from probe import save,learn,interfaces,queries
def svd_basis():
    # Rebuild the orthogonal band polynomials by modified Gram-Schmidt.
    t=np.arange(8)-3.5
    b=[]
    for p in range(8):
        v=t**p
        for _ in range(2):
            for r in b:v-=r*(r@v)
        b.append(v*np.sign(v[-1])/np.linalg.norm(v))
    return np.stack(b,axis=1)/np.sqrt(8)
def design():
    x=E.training(1)[:,:4]
    u=np.log(x[:,0]/.905)
    assert np.max(abs(u))<.35
    c=np.log(x[:,2])
    ell=np.log(x[:,1])+(.23+.1*np.tanh(1.7*c))*u
    groups=[]
    for k in np.unique(x[:,2:],axis=0):
        ix=np.flatnonzero(np.all(x[:,2:]==k,axis=1))
        v=u[ix]
        d=v-v.mean()
        l=float(np.mean(ell[ix]))
        angle=k[1]
        g=dict(i=ix,v=v,d=d,ell=l,h=np.log(k[0]),angle=angle,
               zone=(2 if l>.82 else int(angle>0)),gate=1/(1+np.exp(5*(l-.82))))
        if len(v)==3:
            # Cross product of the constant column and the speed column.
            r=np.cross(np.ones(3),v)
            q=.5*v**2
            r=r*((q@r)/(r@r))
            g.update(r=r,energy=r@r,weight=min(1.,(r@r)/.0009))
        groups.append(g)
    return groups
def subspaces(groups,basis):
    columns=[]
    summaries=np.zeros((5,43,8))
    sizes=np.zeros(5)
    for g in groups:
        if "r" not in g:continue
        i,w,e,r=g["i"],g["weight"],g["energy"],g["r"]
        for j in range(8):
            z=np.zeros((43,8))
            z[i]=np.outer(r/np.sqrt(e),np.sqrt(8)*basis[:,j])
            columns.append(z.ravel())
        for j,q in ((0,1),(1,3),(2+g["zone"],0)):
            summaries[j,i]+=np.outer(w*r/e,basis[:,q])
            sizes[j]+=w
    n=np.array(columns).T
    p=summaries.reshape(5,-1)/(3+sizes)[:,None]
    u=p.T/np.linalg.norm(p,axis=1)
    assert n.shape==(344,56)
    assert np.max(abs(n.T@n-np.eye(56)))<2.e-12
    assert np.max(abs(u.T@u-np.eye(5)))<2.e-12
    assert np.max(abs(u-n@(n.T@u)))<2.e-12
    return n,p,u,3/(sizes[0]+3)
def clipped(r,g):return .8*g["gate"]*min(1.,max(0.,1.4*(.4-r)))
def hill(r,g):return .8*g["gate"]*np.exp(-.5*((r+.32)/.34)**2)
def invert(z,weight,groups,b):
    # z contains only primary forecasts on the original input rows.
    v=z.reshape(43,8)@b
    A=[];height=[];odd=[];third=[]
    for g in groups:
        if "r" not in g:continue
        y=v[g["i"]]
        c=g["r"]@y/g["energy"]
        gate=g["gate"]
        raw=y[:,1].mean()
        f=raw-g["v"].mean()*hill(raw,g)
        h=np.mean(g["v"]**2)/2
        def fn(x):
            t=f-h*(weight*clipped(raw,g)+x)
            return weight*clipped(t,g)+x
        lo,hi=c[1]-1.,c[1]+1.
        assert fn(lo)<=c[1]<=fn(hi)
        for _ in range(60):
            x=(lo+hi)/2
            if fn(x)<c[1]:lo=x
            else:hi=x
        odd.append((lo+hi)/2)
        third.append(c[3]+.36*gate*weight)
        A.append([gate*float(g["angle"]==0),gate*float(g["angle"]>0),1-gate])
        height.append(c[0])
    H=np.linalg.lstsq(np.array(A),np.array(height),rcond=None)[0]
    return np.array([np.mean(odd),np.mean(third),*H]),np.linalg.svd(A,compute_uv=False)
def matrix(groups,mode,stage):
    # Slope correction submatrix for one projection at repeated settings.
    rep=[g for g in groups if len(g["i"])>1]
    ix=min(3,mode)
    shared=[.025,.006,.005,.001][ix]
    smooth=[.085,.014,.012,.003][ix]
    diagonal=[.11 if stage==1 else .22,.017,.012,.002][ix]
    penalty=[.005,.0012,.0011,.00065][ix]
    points=np.array([[g["ell"]/1.2,g["h"]/1.2,g["angle"]/.7] for g in rep])
    k=shared+smooth*np.exp(-.5*np.sum((points[:,None]-points[None,:])**2,axis=2))+diagonal*np.eye(len(rep))
    assert np.linalg.eigvalsh(k).min()>=diagonal-1.e-10
    return k,penalty
def restore_first(z,groups,stage,b,pool,w):
    # Recover group means and centered linear moments from fitted curves,
    # using only mode-specific acceleration and the correction equations.
    modes=z.reshape(43,8)@b
    obs=[]
    for g in groups:
        m=modes[g["i"]]
        v,d=g["v"],g["d"]
        raw=m.mean(0)
        r=raw[1]
        gate=g["gate"]
        t=r-v.mean()*hill(r,g)-.5*np.mean(v**2)*(w*clipped(r,g)+pool[0])
        base=hill(t,g)
        s=np.array([1.+np.tanh(1.35*g["ell"]),base,.52*t+.20*(1-gate),
                    .09-.26*(base/.8)-.15*max(0.,t),*(-.2*raw[4:])])
        a=np.array([gate*pool[2+int(g["angle"]>0)]+(1-gate)*pool[4],
                    w*clipped(t,g)+pool[0],0.,-.36*gate*w+pool[1],0.,0.,0.,0.])
        if len(v)>1:
            actual=(d@(m-.5*np.outer(v*v,a)))/(d@d)
            obs.append((actual-s,v,d,s,a))
    dt=np.stack([r[0] for r in obs])
    alpha=np.zeros_like(dt)
    for mode in range(8):
        k,penalty=matrix(groups,mode,stage)
        alpha[:,mode]=penalty*np.linalg.solve(k,dt[:,mode])
    res=[]
    for i,(ds,v,d,s,a) in enumerate(obs):
        # cross = var * delta_slope + penalty * correction_weight
        cross=np.mean(d*d)*ds+alpha[i]
        res.append(cross+np.mean(d*d)*s+.5*np.mean(d*v*v)*a)
    return np.stack(res)
def main():
    for file,h in E.read("lens-lock.json")["sha256"].items():
        assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==h
    y,earlier,later,a,c=learn("L21")
    groups=design()
    basis=svd_basis()
    n,p,u,weight=subspaces(groups,basis)
    D,meta=T.skeleton(a,c)
    est=D@D.T
    ref=u@u.T
    zero=np.linalg.svd(a)[2][np.linalg.svd(a,compute_uv=False)<T.INACTIVE].T
    out=dict(group_sizes=np.bincount([len(g["i"]) for g in groups]).tolist(),
             zones=np.bincount([g["zone"] for g in groups if "r" in g]).tolist(),
             gates=[[int(g["angle"]>0),float(g["gate"])] for g in groups if "r" in g],
             smallest_distance=float(min(abs(g["ell"]-.82) for g in groups if "r" in g)),
             weights=[float(g["weight"]) for g in groups if "r" in g],prior=float(weight),
             summaries=(p@y).tolist(),
             null_projector=float(np.linalg.norm(n@n.T-zero@zero.T,2)),
             gain_projector=float(np.linalg.norm(ref-est,2)),
             gain_data=float(np.linalg.norm(ref@y-np.array(E.read("probe-L21.json")["gain"]["projection"]))),
             reduced_singular=np.linalg.svd(c@u,compute_uv=False).tolist())
    assert np.max([out[k] for k in ("null_projector","gain_projector","gain_data")])<1.e-7
    assert D.shape==u.shape
    assert np.allclose(out["reduced_singular"],meta["active_values"],rtol=0,atol=1.e-8)
    x=E.training(1)[:,:4]
    f,g=earlier(x),later(x)
    z=np.arange(y.size)+1.
    modes=lambda v:v.reshape(43,8)@basis
    t=[]
    # Include altered response tables far from the point of differentiation.
    both=[y,np.zeros_like(y),np.sin(.5*z),3*np.cos(z),y+np.sin(1.2*z),y-ref@y,y-2*ref@y]
    for v in both:
        ans=[]
        exact=np.stack([q["d"]@modes(v)[q["i"]]/len(q["i"]) for q in groups if len(q["i"])>1])
        for k,fn in enumerate([f,g],1):
            r=fn(v)
            if k==2:
                pred,sv=invert(r,weight,groups,basis)
                ans.append(float(abs(pred-p@v).max()))
            else:pred=np.zeros(5)
            means=max(abs(modes(v-r)[q["i"]].mean(0)).max() for q in groups)
            reconstructed=restore_first(r,groups,k,basis,pred,weight if k==2 else 1.)
            ans.extend([float(means),float(abs(reconstructed-exact).max())])
        t.append(ans)
    assert np.max(t)<1.e-8
    out["height_singular"]=sv.tolist()
    out["inverse_errors"]=t
    out["worst"]=float(np.max(t))
    F,G=earlier(queries()),later(queries())
    A,B=F(y),G(y)
    # Perturb the whole 56-dimensional subspace, remove only its five
    # resolved coefficients or retain only those coefficients.
    trials=[]
    for j in range(1,7):
        w0=np.cos(np.arange(56)*j+.1)
        change=n@w0
        residual=change-ref@change
        orig=F(y+change)
        new=G(y+change)
        trials.append([float(abs(A-orig).max()),float(abs(B-G(y+residual)).max()),
                 float(abs(new-G(y+ref@change)).max()),float(abs(B-new).max())])
    out["mixed_cases"]=trials
    assert np.max(np.array(trials)[:,:3])<1.e-9
    assert np.min(np.array(trials)[:,3])>1.e-3
    print({key:v for key,v in out.items() if key not in ("inverse_errors","mixed_cases")})
    print("mixed",np.max(trials,axis=0))
    save("reconstruct.json",out)
if __name__=="__main__":main()
