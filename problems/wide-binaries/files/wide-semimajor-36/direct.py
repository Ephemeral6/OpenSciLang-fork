"""Independent single-system check by eliminating log gravity instead of eccentricity."""
from pathlib import Path
import argparse
import numpy as np
from scipy.special import ndtri,betaincinv
from scipy.stats import qmc
from setup_data import load,write
from scipy.integrate import quad

SELECT=("free","flat_window","sharp","sharp_window","smooth","smooth_window")
LEVELS=(.16,.50,.84)


def proposal(L,t,p,sigma):
    # Divide the 50:50 mixture density by the uniform cosine density 1/2.
    return .5+L*t/(np.sqrt(2*np.pi)*sigma*p**3)


def tests(views):
    data=[]
    for j in (1,3,6,59,72):
        r,t,_,_=views[j-1]
        # In the measured depth variable l, integrate the ratio with
        # respect to dz/2, dz/dl = t^2/(t^2+l^2)^(3/2).
        def density(l):
            x=np.hypot(t,l)
            L=np.exp(-.5*((l-r.ell)/r.width)**2)
            ratio=proposal(L,t,t/x,r.width)
            return ratio*.5*t*t/x**3
        v,err=quad(density,-np.inf,np.inf,epsabs=2e-11,epsrel=2e-11,limit=300)
        wrong=.5*(v+.5)
        assert abs(v-1)<1e-9 and abs(wrong-.75)<1e-9
        data.append([j,v,wrong])
    return data


def weights(view,k,power):
    r,rho,f,s_table=view
    seed=np.random.SeedSequence([243996,k,r.i]).generate_state(1)[0]
    u=qmc.Sobol(7,scramble=True,seed=int(seed)).random_base2(power)
    # Verify coordinate stratification before any inverse transforms.
    n=len(u)
    for a in u.T:
        assert np.all(np.bincount((a*n).astype(int),minlength=n)==1)
    u=u.clip(1e-14,1-1e-14)
    v=r.y+r.sigma*ndtri(u[:,:3])
    speed=np.linalg.norm(v,axis=1)
    b=.021*ndtri(u[:,3])
    T=1.+f*ndtri(u[:,4])
    assert (T>.8).all()
    t=T*rho
    # Proposal for the signed direction cosine, half uniform and half
    # a normal distribution on line-of-sight separation in units of s_mean.
    h=u[:,5]
    uniform=h<.5
    z=np.empty(len(h))
    z[uniform]=h[uniform]*4-1
    d=r.ell+r.width*ndtri(np.clip(2*h[~uniform]-1,1e-14,1.-1e-14))
    z[~uniform]=d/np.hypot(t[~uniform],d)
    p=np.sqrt(1.-z*z)
    L=np.exp(-.5*((t*z/p-r.ell)/r.width)**2)
    prop=proposal(L,t,p,r.width)
    F=2*betaincinv(1.5,2.5,u[:,6])
    h1=p*(v[:,:2] @ r.sky)
    h2=v[:,2]*z
    valid=np.zeros(len(p))
    for a in (1,-1):
        c=(a*h1+h2)/speed
        e2=1-F*(2-F)*(1-c*c)
        valid+=.5*((e2>.001**2)&(e2<.999**2))
    g=np.log10(speed/r.vc)+.5*np.log10(t/(F*p))-.5*b
    valid*=(abs(g)<1)&(abs(b)<1)
    w=(r.vc/speed)**3*L*valid/(T*prop)
    axis=r.s*t/(p*(2-F))
    lna=np.log(axis/5000.)
    sharp=np.exp(-.6*np.maximum(lna,0.))
    smooth=np.exp(-.6*np.logaddexp(0.,lna))
    win=(np.log(axis/s_table)>-1)&(np.log(axis/s_table)<2.5)
    assert np.all(axis/s_table>np.exp(-1.))
    return g,axis,np.array([a for value in (w,w*sharp,w*smooth) for a in (value,value*win)])


def run_one(view,power,batches):
    i=view[0].i
    grid=[]
    for k in range(batches):
        g,axis,wt=weights(view,k,power)
        order=np.argsort(g)
        for j,key in enumerate(SELECT):
            v=wt[j,order]
            pos=v>0
            cum=(np.cumsum(v)-.5*v)/v.sum()
            q=np.interp(LEVELS,cum[pos],g[order[pos]])
            p=np.sum(wt[j,g<=0])/v.sum()
            lost=1-wt[j+1].sum()/wt[j].sum() if j%2==0 else 0.
            grid.append([i,key,k,v.sum(),*q,p,lost])
    return grid


def main(root,out,power,batches):
    views,groups=load(root)
    out.mkdir(parents=True,exist_ok=True)
    write(out/"proposal.csv","id correct_integral wrong_half_coefficient",tests(views))
    records=[]
    # Keep the Sobol initialization and all draws on one thread.
    for k,v in enumerate(views,1):
        records.extend(run_one(v,power,batches))
        if k%15==0:
            print(k,"of",len(views),flush=True)
    write(out/"direct.csv","id method batch weight q16 median q84 p_le_0 lost",records)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--power",type=int,default=16)
    p.add_argument("--batches",type=int,default=8)
    main(**vars(p.parse_args()))
