"""Perturb reported velocities in pairs. No projection to allowed orbits.
Gaussian perturbation around the printed values is a sensitivity experiment.
"""
from pathlib import Path
from math import sqrt
import sys
import numpy as np

from member_data import ARCH,OTHER,catalog,ordered,write
from measure import groups,score

SEED=170325
BLOCK=2048
REPS=131072


def moments(a,mode):
    p,ep,r,er,v,ev,h=a.T
    if mode=="scalar":
        x=v[:,None]
        s=ev[:,None]
    else:
        x=np.column_stack((p,r))
        s=np.column_stack((ep,er))
    t=.05 if mode=="mass" else 0.
    obs=h*np.sum(x**2,axis=-1)
    mean=obs+h*np.sum(s**2,axis=-1)
    var=h**2*np.sum(4*x**2*s**2+2*s**4,axis=-1)
    mu=mean*np.exp(t*t/2)
    return obs,mu,(var+mean**2)*np.exp(2*t*t)-mu**2


def variables(g,ids):
    design=[]
    ix={}
    for key in ["st","v2","v5","common32"]:
        ix[key]=np.array([j for j,i in enumerate(ids) if i in g[key]])
        p=np.zeros(len(ids))
        p[ix[key]]=1/len(ix[key])
        design.append(p)
    for i,j in [(0,2),(0,1),(1,2)]:
        design.append(design[i]-design[j])
    return ix,np.array(design)


def perturb(x,rng,n):
    p,ep,r,er,v,ev,h=x.T
    a,b,c,d=rng.normal(size=(4,n,len(x)))
    q=h*((p+a*ep)**2+(r+b*er)**2)
    return {"component":q,"scalar":h*(v+c*ev)**2,"mass":q*np.exp(-.05*d)}


def evaluate(q,ix):
    z=[]
    for idx in ix.values():
        y=q[:,idx]
        z.append(np.stack([y.mean(axis=1),np.count_nonzero(y>1,axis=1),
                           np.median(np.sqrt(y),axis=1)],axis=-1))
    return np.stack([*z,z[0]-z[2],z[0]-z[1],z[1]-z[2]],axis=1)


def experiment(base,g,tag):
    rng=np.random.Generator(np.random.PCG64(SEED))
    ids=g["union40"]
    x=np.asarray([score(t)["data"] for i,t in enumerate(base.values(),1) if i in ids])
    ix,D=variables(g,ids)
    assert np.count_nonzero(D[4])==8 and np.allclose(D[4],D[5]+D[6])
    assert REPS%BLOCK==0
    tags=[*ix,"st-v5","st-v2","v2-v5"]
    modes=["component","scalar","mass"]
    arrays={mode:[] for mode in modes}
    exceed={mode:np.zeros(len(ids),int) for mode in modes}
    for _ in range(REPS//BLOCK):
        for mode,q in perturb(x,rng,BLOCK).items():
            arrays[mode].append(evaluate(q,ix))
            exceed[mode]+=np.sum(q>1,axis=0)
    result=[]
    byid=[]
    for mode in modes:
        vals=np.concatenate(arrays[mode])
        obs,mu,var=moments(x,mode)
        predicted=D @ mu
        sd=np.sqrt((D*D) @ var)
        measured=vals[:,:,0].mean(axis=0)
        spread=vals[:,:,0].std(axis=0,ddof=1)
        discrepancy=abs(predicted-measured)/sd*sqrt(REPS)
        assert discrepancy.max()<6 and np.max(abs(spread/sd-1))<.02
        print(tag,mode,"moment z, sd relative error",discrepancy.max(),max(abs(spread/sd-1)))
        for i,key in enumerate(tags):
            u=vals[:,i]
            if key=="st-v5":
                print(key,"plug, expected, sd",D[i] @ obs,predicted[i],sd[i],
                      "Q, count, median above 0",np.mean(u>0,axis=0))
            for j,stat in enumerate(["mean_q","count","median_eta"]):
                w=u[:,j]
                simp=[D[i] @ obs,predicted[i],sd[i]] if j==0 else ["","",""]
                result.append([tag,mode,key,stat,*simp,w.mean(),w.std(ddof=1),
                               *np.quantile(w,[.025,.16,.5,.84,.975]),
                               np.mean(w>0),np.mean(w==0),np.mean(w<0)])
        byid.extend([tag,mode,i,k/REPS] for i,k in zip(ids,exceed[mode]))
    return result,byid


def main(root,dest):
    summary=[]
    individual=[]
    for tag,name in [("corrected",ARCH),("other",OTHER)]:
        base=catalog(root,name)
        g=groups(ordered(dest/"membership.csv",base))
        summary1,parts=experiment(base,g,tag)
        summary.extend(summary1)
        individual.extend(parts)
    write(dest/"noise.csv","input mode selection statistic plugin exact_mean exact_sd mean sd "
          "q025 q16 q50 q84 q975 positive zero negative",summary)
    write(dest/"crossings.csv","input mode id fraction_above",individual)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
