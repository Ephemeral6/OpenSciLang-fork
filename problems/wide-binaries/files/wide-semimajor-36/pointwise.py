"""Separate check on a narrower gravity grid. Draw the mass explicitly with
a velocity and mass importance mixture, changing the depth proposal as well.
"""
from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import log,exp,sqrt
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from numba import njit
from setup_data import load,write
from direct import SELECT
from thermal import ll,probability,summaries

G=np.arange(-40,101)/250.


def draw(view,k,power):
    r,ratio,f,cat=view
    seed=np.random.SeedSequence([242298,r.i,k]).generate_state(1)[0]
    u=qmc.Sobol(7,scramble=True,seed=int(seed)).random_base2(power)
    u=u.clip(1e-14,1-1e-14)
    direction=np.r_[-2*r.y*r.sigma/np.dot(r.y,r.y),.021*np.log(10.)]
    direction/=np.linalg.norm(direction)
    offsets=np.array([0.,2.,4.,6.,8.,10.])
    probs=np.array([.60,.16,.10,.07,.04,.03])
    shift=offsets[np.searchsorted(probs.cumsum(),u[:,0])]
    gauss=ndtri(u[:,1:5])+direction*shift[:,None]
    dot=gauss @ direction
    prop=np.exp(dot[:,None]*offsets-.5*offsets**2) @ probs
    v=(r.y+r.sigma*gauss[:,:3])/r.vc
    m=.021*gauss[:,3]
    T=1+f*ndtri(u[:,5])
    assert np.all(T>.8)
    t=T*ratio
    # Half uniform in cos(view) and half uniform in sqrt(1-|cos(view)|).
    # The normalizing factor is with respect to a uniform cosine.
    h=2*u[:,6]-1.
    a=abs(h)
    z=np.sign(h)*np.where(a<=.5,2*a,1.-(2*a-1.)**2)
    p=np.sqrt(1-z**2)
    prop*=.5+.25/np.sqrt(1-abs(z))
    weight=np.exp(-.5*((t*z/p-r.ell)/r.width)**2)*(abs(m)<1)/(T*prop)
    v2=np.sum(v*v,axis=1)
    sky=p*(v[:,:2] @ r.sky)
    depth=z*v[:,2]
    return np.column_stack((10.**m*p/t,v2,r.s*t/p,weight,
                            (sky+depth)**2/v2,(sky-depth)**2/v2))


@njit(nogil=True)
def curves(data,gamma,cat):
    result=np.zeros((6,len(gamma)))
    for k in range(len(gamma)):
        for i in range(len(data)):
            scale,v2,r,w,x,y=data[i]
            q=gamma[k]*scale
            F=v2/q
            if F>=2.:
                continue
            prod=F*(2.-F)
            ok=int(.001**2<1.-prod*(1.-x)<.999**2)
            ok+=int(.001**2<1.-prod*(1.-y)<.999**2)
            if not ok:
                continue
            val=.5*ok*w*((2.-F)/q)**1.5
            a=r/(2.-F)
            wt1=exp(-.6*max(0.,log(a/5000.)))
            wt2=exp(-.6*log(1.+a/5000.))
            inside=-1.<log(a/cat)<2.5
            for j,weight in enumerate((1.,wt1,wt2)):
                result[2*j,k]+=val*weight
                if inside:
                    result[2*j+1,k]+=val*weight
    return result/len(data)


def main(root,out,power,batches,workers):
    views,groups=load(root)
    out.mkdir(parents=True,exist_ok=True)
    def solve(v):
        return np.stack([curves(draw(v,k,power),10.**(2*G),v[3]) for k in range(batches)])
    data=[solve(views[0])]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i,a in enumerate(pool.map(solve,views[1:]),2):
            data.append(a)
            if i%15==0:
                print(i,"of",len(views),flush=True)
    raw=np.stack(data,axis=1)
    rec=[]
    for key,ids in groups.items():
        b=raw[:,np.array(ids)-1]
        val=summaries(probability(ll(b.mean(axis=0)).sum(axis=0),G),G)
        bybatch=summaries(probability(ll(b).sum(axis=1),G),G)
        for j,name in enumerate(SELECT):
            se=bybatch[:,j,0].std(ddof=1)/np.sqrt(batches)
            rec.append([key,name,*val[j],se,*bybatch[:,j,0]])
    write(out/"pointwise.csv","group method median minus plus q16 q84 q025 q975 p_le_0 gamma50 se "
          +" ".join(f"batch{k}" for k in range(batches)),rec)
    np.savez(out/"point.npz",axis=G,raw=raw)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--power",type=int,default=15)
    p.add_argument("--batches",type=int,default=8)
    p.add_argument("--workers",type=int,default=2)
    main(**vars(p.parse_args()))
