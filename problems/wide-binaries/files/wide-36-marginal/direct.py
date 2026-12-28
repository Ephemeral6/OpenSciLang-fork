"""Cross-check against direct evaluation at each log-gamma node.

Nuisance parameters here are FIXED. Systemic velocity is integrated out as
a Gaussian covariance. We draw mean anomaly and solve Kepler's equation,
rather than drawing eccentric anomaly with a weight. The broad and 5% axis
likelihoods are evaluated at the requested gamma, with no trial a or binning.
For exact-separation limits we use the analytic common log-mass convolution.
"""
from pathlib import Path
from time import perf_counter
from math import exp,log,pi,sqrt
import argparse
import numpy as np
from scipy.special import ndtri,gammaincinv
from scipy.stats import qmc
from scipy.integrate import cumulative_trapezoid
from numba import njit

from density import GRID,STEP,Grid,batch,log_curves
from latent import AU,K,G,SUN,catalog,save

FIXED=("bpl_code","bpl_05","bpl_limit","box_limit","geo_n","geo_z","geo_z_code")
JPM=.05
JRV=10.
TAU=.05/sqrt(2.)


def direct_samples(record,power,seed):
    r=record
    # The two PM observations are multiplied by K*d to put all rows in m/s.
    # Compose the two component-velocity maps separately, including the
    # right-ascension sign of the pinned implementation.
    U=np.diag([-r.d/r.dist[0],r.d/r.dist[0],1.]) @ r.basis[0]
    V=np.diag([-r.d/r.dist[1],r.d/r.dist[1],1.]) @ r.basis[1]
    common=V-U
    cov=30000**2*(common @ common.T)
    cov[np.arange(2),np.arange(2)]+=(K*r.d)**2*(r.pmcode**2+JPM**2)
    # A Student t with 5 degrees of freedom is a normal scaled by sqrt(5/chi2).
    u=np.clip(qmc.Sobol(9,seed=int(seed),scramble=True).random_base2(power),1e-14,1-1e-14)
    precision=2*gammaincinv(2.5,u[:,0])/5
    z=ndtri(u[:,1:6])
    L=np.linalg.cholesky(cov[:2,:2])
    offdiag=np.linalg.solve(L,cov[:2,2])
    variance=cov[2,2]-offdiag @ offdiag+((r.rverr*1000)**2+40**2+JRV**2)/precision
    draw=np.column_stack((z[:,:2] @ L.T,z[:,:2] @ offdiag+z[:,2]*np.sqrt(variance)))
    y=np.r_[r.pm*(K*r.d),1000*r.rv]
    mass=r.mass*np.exp(TAU*np.column_stack((z[:,3],-z[:,3])))
    total=mass.sum(axis=1)
    matrices=-(mass[:,0,None,None]*V+mass[:,1,None,None]*U)/total[:,None,None]
    v=np.linalg.solve(matrices,(y-draw)[...,None])[...,0]
    speed=np.sqrt((v*v).sum(axis=1))
    weight=1/(abs(np.linalg.det(matrices))*(speed/300)**3)
    direction=v/speed[:,None]
    e=np.minimum(.98,u[:,6]**(1/(2.0 if r.s/AU<3000 else 2.2)))
    M=2*np.pi*u[:,7]
    # Monotonic root by bisection, even at high eccentricity.
    lo,hi=np.zeros_like(M),np.full_like(M,2*pi)
    for _ in range(47):
        mid=(lo+hi)/2
        mask=mid-e*np.sin(mid)<M
        lo=np.where(mask,mid,lo)
        hi=np.where(mask,hi,mid)
    E=(lo+hi)/2
    assert np.max(abs(E-e*np.sin(E)-M))<1e-12
    R=1-e*np.cos(E)
    vel2=2/R-1
    # Reflect E if necessary. The uniform phase prior is symmetric on the orbit.
    co=e*np.sin(E)/(R*np.sqrt(vel2))
    si=np.sqrt((1-co)*(1+co))
    chi=u[:,8]*2*pi
    ax=np.cross(direction,r.basis[0,2])
    ax/=np.sqrt((ax*ax).sum(axis=1))[:,None]
    ortho=np.cos(chi)[:,None]*ax+np.sin(chi)[:,None]*np.cross(ax,direction)
    pos=direction*co[:,None]+ortho*si[:,None]
    tu=pos @ r.basis[0].T
    pn=np.hypot(tu[:,0],tu[:,1])
    pz=np.maximum(1e-6,np.hypot(pos[:,0],pos[:,1]))
    # For gamma=1 the inferred a/s is B with log-mass contrast alone.
    B=G*SUN*total*vel2/(r.s*speed**2)
    return np.ascontiguousarray(np.array([B,B*np.exp(TAU*z[:,4]),R,pn,pz,weight]))


@njit
def direct_likelihood(samples,xgrid,sunit,frac):
    dx=xgrid[1]-xgrid[0]
    gamma=np.exp(xgrid)
    out=np.zeros((7,len(xgrid)))
    for i in range(samples.shape[1]):
        B=samples[0,i]
        full=samples[1,i]
        R=samples[2,i]
        n=samples[3,i]
        z=samples[4,i]
        weight=samples[5,i]
        # Keep the entire allowed axis range at fixed gamma.
        a=max(0,int(np.ceil((-1-log(full)-xgrid[0])/dx)))
        b=min(len(xgrid),int(np.floor((2.5-log(full)-xgrid[0])/dx))+1)
        for j in range(a,b):
            axis=full*gamma[j]
            if not (exp(-1)<=axis<=exp(2.5)):
                continue
            d=axis*R*n-1.
            val=weight*(1+sunit*axis)**(-.6)
            out[0,j]+=val*exp(-.5*(d/frac)**2)
            out[1,j]+=val*exp(-.5*(d/.05)**2)
        # Integrate over the scalar mass perturbation at every grid point.
        axis_exact=1/(R*n)
        in_box=exp(-1)<=axis_exact<=exp(2.5)
        for index in range(2):
            center=-log(B*R*(n if index==0 else z))
            start=max(0,int((center-9*TAU-xgrid[0])/dx))
            stop=min(len(xgrid),int((center+9*TAU-xgrid[0])/dx)+2)
            for j in range(start,stop):
                a0=weight*exp(-.5*((xgrid[j]-center)/TAU)**2)
                if index==0:
                    out[4,j]+=a0
                    if in_box:
                        out[2,j]+=a0*(1+sunit*axis_exact)**(-.6)
                        out[3,j]+=a0
                else:
                    out[5,j]+=a0
                    out[6,j]+=a0*exp(-.5*((n/z-1)/frac)**2)
    return out


def cdf(logvals):
    v=np.exp(logvals-logvals.max(axis=-1,keepdims=True))
    u=cumulative_trapezoid(v,GRID,axis=-1,initial=0)
    return u/u[...,[-1]]


def run(root,out,power,count,offset):
    out.mkdir(parents=True,exist_ok=False)
    g=Grid(1,1,1)
    g.pm[:]=JPM
    g.rv[:]=JRV
    a=np.zeros((2,len(FIXED),len(GRID)))
    start=perf_counter()
    for idx,r in enumerate(catalog(root)):
        combined=np.zeros_like(a)
        for l in range(count):
            seed=np.random.SeedSequence([82137,offset+l,r.i]).generate_state(2)
            draw=direct_samples(r,power,seed[0])
            d=direct_likelihood(draw,GRID,r.s/(5000*AU),r.code)
            h=batch(r,g,power,seed[1],FIXED,marginal_mass=True)
            t=np.exp(log_curves(h,np.sqrt(TAU**2-STEP**2/6)))[:,:,0]
            combined[0]+=d
            combined[1]+=t
        a+=np.log(np.maximum(1e-250,combined))
        if idx%6==5:
            print("direct",idx+1,"of 36",round(perf_counter()-start,2),flush=True)
    F=cdf(a)
    records=[]
    for j,tag in enumerate(FIXED):
        p,q=F[:,j]
        left,right=[np.exp(np.interp([.16,.5,.84],u,GRID)) for u in (p,q)]
        records.append([tag,*left,*right,right[1]-left[1],max(abs(p-q))])
        print(tag,*(round(v,6) for v in records[-1][1:]))
    save(out,"direct","case direct16 direct50 direct84 transported16 transported50 transported84 "
         "difference sup_cdf",records)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("inputs",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--power",type=int,default=16)
    p.add_argument("--count",type=int,default=4)
    p.add_argument("--start",type=int,default=0)
    a=p.parse_args()
    run(a.inputs,a.out,a.power,a.count,a.start)
