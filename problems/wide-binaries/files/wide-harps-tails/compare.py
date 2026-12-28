"""Measure the archive and the posterior before and after angle selection."""
from pathlib import Path
import sys
import gc
import numpy as np

from states import (problem,write,read,IDS,LEVELS,TURN,BATCHES,FIELDS,sample,
                    factors,copy_test,turns,unroll,quantiles,forward,target)

POWER=18
SUBS=("full","inclination","depth_sky","raw_turn","geometry")
CURVES=np.arange(-1000,1001)/1000.
CUTS=(-.20,-.10,-.05,-.01,0.,.01,.02,.05,.10,.15)
Q="q16 q50 q84"
EVENTS="p0 p02 p10"


def mass(y,t,w):
    return w[y>=t].sum()/w.sum()


def diagnostics(r,root,d,grid):
    x=read(root,r.i)
    p,z,F,c,side,ez,speed,chi,vz,vx=factors(x,d).T
    masks=copy_test(r,x,z,c,ez,side)
    assert all(m.all() for m in masks)
    np.testing.assert_allclose(x[:,5],np.log10(speed/r.vc)-.5*(x[:,4]+np.log10(p*F)),
                               atol=2e-12,rtol=0)
    k,angle=turns(r,x)
    start,delta=turns(r,grid[None,:])
    assert np.all(k==start[0]) and int(start[0])==TURN[r.i]
    print(r.i,"grid",grid,"turn",start[0],flush=True)
    # Cyclically displace only Gamma. Forward velocities scale by 10^delta.
    part=np.ascontiguousarray(x[::17])
    chi0=chi[::17]
    bad=part.copy()
    bad[:,5]=np.roll(bad[:,5],1)
    err=factors(bad,d)[:,7]
    assert np.median(err)>2*np.median(chi0)
    # Move either angle 360 degrees at identical orbital states.
    ok=part[::7]
    same=ok.copy()
    same[:,2]-=360.
    diff=np.max([abs(target(a,d)-target(b,d)) for a,b in zip(ok,same)])
    assert diff<1.e-7 and np.all(turns(r,same)[0]==start[0]-1)
    diag=[r.i,len(x),start[0],delta[0],k.min(),k.max(),angle.min(),angle.max(),
          (x[:,2]+x[:,3]).min(),(x[:,2]+x[:,3]).max(),*grid,
          len(part),np.median(chi0),np.median(err),len(ok),diff]
    print("angle and controls",diag,flush=True)
    return dict(Gamma=x[:,5],P=p,F=F,e=x[:,0],omega=x[:,2],nu=x[:,3],inc=x[:,1],
                Z=z,cosine=c,ez=ez,speed=speed,b=x[:,4],chi2=chi),diag


def preprocess(r,out):
    tmp=[]
    batches=[]
    for j in range(BATCHES):
        a=sample(r,j,POWER)
        v,weights=unroll(a)
        for k,w in weights.items():
            qr=quantiles(v["Gamma"],w)
            vals=[mass(v["Gamma"],t,w) for t in LEVELS]
            batches.append([r.i,k,j,len(w),np.count_nonzero(w),w.sum()/weights["full"].sum(),
                            *qr,*vals])
        tmp.append(a)
    return np.vstack(tmp),batches


def compare(u,sort_a,v,w):
    # Return median/interval/mean and supremum of the empirical CDF gap.
    # Only the last step at a tied knot is used. No two-sample p-value.
    keep=w>0
    val=v[keep]
    weight=w[keep]
    if len(weight)==0:
        return [""]*5
    j=np.argsort(val)
    x=val[j]
    y=weight[j]
    cw=np.cumsum(y)
    obs=np.interp([.16,.50,.84],(cw-.5*y)/cw[-1],x)
    mean=np.dot(y,x)/cw[-1]
    last=np.r_[x[1:]!=x[:-1],True]
    first=np.r_[True,x[1:]!=x[:-1]]
    a=np.searchsorted(sort_a,x[last],side="right")/len(u)
    b=np.searchsorted(sort_a,x[first],side="left")/len(u)
    # CDF of the reference can only increase between adjacent knots.
    gap=max(np.max(abs(a-cw[last]/cw[-1])),
            np.max(abs(b-(cw[first]-y[first])/cw[-1])))
    return [*obs,mean,gap]


def stats(r,arch,combined,store):
    data,weights=unroll(combined)
    archive=np.ones(len(arch["Gamma"]))
    names=("archive",*SUBS)
    for k in arch:
        measured=np.sort(arch[k])
        store["marginals"].append([r.i,"archive",k,*np.quantile(measured,[.16,.50,.84]),measured.mean(),0.])
        # Selected marginal comparisons use the actual CDF jump locations.
        for name in SUBS:
            if name=="depth_sky" and k!="Gamma":
                continue
            if name not in ("geometry","full") and k not in ("Gamma","F","P"):
                continue
            q=compare(arch[k],measured,data[k],weights[name])
            store["marginals"].append([r.i,name,k,*q])
            if k=="Gamma":
                print(r.i,name,"Gamma",np.round(q,6),flush=True)
    curves=[CURVES]
    for name in names:
        y,w=(arch,archive) if name=="archive" else (data,weights[name])
        g=y["Gamma"]
        pos=w>0
        mass0=w.sum()/(len(w) if name=="archive" else weights["full"].sum())
        med=quantiles(g,w)
        tails=[mass(g,t,w) for t in LEVELS]
        store["summary"].append([r.i,name,int(pos.sum()),mass0,*med,*tails])
        print(r.i,name,"mass",mass0,"p",np.round(tails,8),flush=True)
        z=[np.log10(y["speed"]/r.vc),-.5*np.log10(y["P"]),-.5*np.log10(y["F"]),-.5*y["b"]]
        np.testing.assert_allclose(sum(z),g,atol=1e-11,rtol=0)
        store["terms"].append([r.i,name,*[np.average(a,weights=w) for a in (g,*z)]])
        for threshold in CUTS:
            yes=g>=threshold
            k=yes&pos
            wt=w[k]
            def average(x):
                return np.average(x[k],weights=wt) if len(wt) else ""
            pre=[r.i,name,threshold,int(k.sum()),wt.sum()/w.sum()]
            vals=[average(y[a]) for a in ("P","F","e","Z","cosine","ez","chi2")]
            events=[average(y["P"]<.2),average(y["F"]<.10),average(y["e"]>.9)]
            store["tails"].append([*pre,*vals,*events])
        idx=np.searchsorted(CURVES,g,side="left")
        c=np.cumsum(np.bincount(idx,weights=w,minlength=len(CURVES)))[:len(CURVES)]/w.sum()
        curves.append(c)
    store["curves"].extend([r.i,*q] for q in zip(*curves))


def run(root,out):
    out.mkdir(parents=True,exist_ok=True)
    label={"summary":"pilot sample valid weight_fraction "+Q+" "+EVENTS,
           "batches":"pilot sample batch valid_draws selected weight_fraction "+Q+" "+EVENTS,
           "diagnostics":"pilot n grid_turn grid_offset min_turn max_turn min_offset max_offset "
                         "min_sum max_sum grid_e grid_i grid_omega grid_nu grid_b grid_Gamma "
                         "control_n chi2v shift_chi2v copy_n max_logpdf_gap",
           "marginals":"pilot sample variable "+Q+" mean cdf_gap",
           "terms":"pilot sample mean_gamma speed projection F mass",
           "tails":"pilot sample threshold n fraction mean_P mean_F mean_e mean_Z mean_cosine mean_ez "
                   "mean_chi2 p_P_lt_02 p_F_lt_010 p_e_gt_09",
           "curves":"pilot Gamma archive "+" ".join(SUBS)}
    store={k:[] for k in label}
    for i in IDS:
        r,grid,d=problem(root,i)
        arch,diag=diagnostics(r,root,d,grid)
        store["diagnostics"].append(diag)
        combined,batches=preprocess(r,out)
        store["batches"].extend(batches)
        stats(r,arch,combined,store)
        del arch,combined
        gc.collect()
    for k in store:
        write(out/(k+".csv"),label[k],store[k])


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
