"""Integrate the explicit semimajor axis under Gaussian projected-distance errors."""
from math import exp,sqrt
from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter
import numpy as np
from numba import njit
from scipy.special import ndtri
from scipy.ndimage import gaussian_filter1d
from setup_data import load,write
from thermal import nodes,scrambled,probability,summaries,ll
from orbit_data import LN,MASS,E_LOW,E_HIGH

# All use exactly the same 3D velocity measurement and depth likelihood except
# the explicitly labelled extra radial-velocity error diagnostic.
NAMES=("mean_exact","primary_exact","free","flat_window","sharp","sharp_window",
       "smooth","smooth_window","sharp_primary","smooth_primary","jitter250")
COLS="median minus plus q16 q84 q025 q975 p_le_0 gamma50"
ALPHA=1-E_HIGH**2
BETA=1-E_LOW**2
LOWER=exp(-1.)
UPPER=exp(2.5)


@njit(nogil=True)
def kernel(samples,inv,ratio,A,factor):
    # samples columns follow draws(). inv = 10**(-2*Gamma-b) before
    # integrating b. Velocities and projected distances are scaled using
    # the inverse-variance mean distance for all variants.
    grid=len(inv)
    neg=-inv
    result=np.zeros((11,grid))
    for k in range(len(samples)):
        u,h,p,z,sm,sp,weight,ratio_draw,uj,sjm,sjp=samples[k]
        for mode in range(4):
            if mode==0:
                t=1.
            elif mode==1:
                t=ratio
            else:
                t=ratio_draw
            g=uj if mode==3 else u
            m=sjm if mode==3 else sm
            b=sjp if mode==3 else sp
            lower=np.searchsorted(neg,-2./(g*t))
            # weight is the depth likelihood for a given model scale t.
            # The dT/T factor, with T centered at 1, contributes ratio/t.
            w=exp(-.5*((t*z-weight)*h)**2)*(t/p)**1.5
            if mode>=2:
                w*=ratio/t
            for j in range(lower,grid):
                x=inv[j]
                F=g*t*x
                bar=2.-F
                if bar<=0:
                    continue
                a=F*bar
                accepted=int(ALPHA<a*m<BETA)+int(ALPHA<a*b<BETA)
                if accepted==0:
                    continue
                q=bar*x
                val=.5*accepted*q*sqrt(q)*w
                if mode!=2:
                    result[10 if mode==3 else mode,j]+=val
                    continue
                # L = a/s_M, actual semimajor axis in units of the
                # implicitly adopted projected separation.
                L=t/(p*bar)
                y=L*A
                sharp=1. if y<=1. else y**(-.6)
                smooth=(1.+y)**(-.6)
                result[2,j]+=val
                result[4,j]+=sharp*val
                result[6,j]+=smooth*val
                if LOWER*factor<L<UPPER*factor:
                    result[3,j]+=val
                    result[5,j]+=sharp*val
                    result[7,j]+=smooth*val
                if LOWER*ratio<L<UPPER*ratio:
                    result[8,j]+=sharp*val
                    result[9,j]+=smooth*val
    return result/len(samples)


def draws(r,ratio,f,u):
    v=(r.y+r.sigma*ndtri(u[:,:3]))/r.vc
    z=2*u[:,3]-1
    T=1.+f*ndtri(u[:,4])
    assert np.all(T>.8)
    p=np.sqrt(1-z*z)
    def angles(a):
        sky=p*(a[:,0]*r.sky[0]+a[:,1]*r.sky[1])
        depth=z*a[:,2]
        v2=(a*a).sum(axis=1)
        return v2/p,1.-(sky-depth)**2/v2,1.-(sky+depth)**2/v2
    t,sm,sp=angles(v)
    v[:,2]=(r.y[2]+np.hypot(r.sigma[2],250.)*ndtri(u[:,2]))/r.vc
    tj,jm,jp=angles(v)
    return np.column_stack((t,np.full(len(t),1./r.width),p,z/p,sm,sp,
                            np.full(len(t),r.ell),ratio*T,tj,jm,jp))


def calculate(view,count,power,start,grid,pad):
    r,ratio,f,cat=view
    answers=[]
    for j in range(start,start+count):
        raw=draws(r,ratio,f,scrambled([240906,r.i,j],power,dim=5))
        kernel_raw=kernel(raw,np.exp(-LN*grid),ratio,r.s/5000.,cat/r.s)
        v=gaussian_filter1d(kernel_raw,.5*MASS/(grid[1]-grid[0]),axis=-1,
                            mode="constant",truncate=8.)[:,pad:-pad]
        answers.append(v)
    return np.stack(answers)


def main(root,out,workers,batches,grid,power,start):
    data,groups=load(root)
    out.mkdir(parents=True,exist_ok=False)
    x,pad=nodes(grid)
    domain=x[pad:-pad]
    start_time=perf_counter()
    def solve(view):
        return calculate(view,batches,power,start,x,pad)
    values=[solve(data[0])]
    with ThreadPoolExecutor(max_workers=workers) as executor:
        for j,a in enumerate(executor.map(solve,data[1:]),2):
            values.append(a)
            if j%5==0:
                print("pairs",j,"seconds",round(perf_counter()-start_time,1),flush=True)
    m=np.stack(values,axis=1)
    assert m.shape==(batches,75,len(NAMES),2*grid+1) and np.isfinite(m).all() and m.min()>=0.
    np.savez(out/"curve.npz",values=m,configuration=[batches,grid,power,start])
    full=ll(m.mean(axis=0))
    for group in ("v5","st","common","v5_34"):
        p=probability(full[np.array(groups[group])-1].sum(axis=0),domain)
        print(group,np.round(summaries(p,domain)[:,0],7))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--batches",type=int,default=8)
    p.add_argument("--grid",type=int,default=400)
    p.add_argument("--power",type=int,default=15)
    p.add_argument("--start",type=int,default=0)
    main(**vars(p.parse_args()))
