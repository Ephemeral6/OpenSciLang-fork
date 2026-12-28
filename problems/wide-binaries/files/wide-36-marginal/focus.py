"""Importance sample chi near equal projections for tight off-axis widths."""
from pathlib import Path
from math import atan2,acos,cos,sin,sqrt,pi,tan,tanh,atan
import argparse

import numpy as np
from numba import njit

from density import Grid,STEP,catalog
from integrate import compute
from latent import unit


@njit
def make_proposal(k,scalar,width):
    # k[i,j,:] = (constant, cos coefficient, sin coefficient) of
    # the dot product of the radius with the sight line (j=0) or pole (1).
    n=len(scalar)
    samples=np.empty(n)
    ratio=np.empty(n)
    center=np.empty(4)
    tau=np.empty(4)
    fraction=.2
    for i in range(n):
        for j in range(2):
            flip=1 if j==0 else -1
            a=k[i,0,0]+flip*k[i,1,0]
            b=k[i,0,1]+flip*k[i,1,1]
            d=k[i,0,2]+flip*k[i,1,2]
            # Closest extrema when this factor cannot vanish.
            phi=atan2(d,b)
            root=acos(max(-1.,min(1.,-a/max(1e-16,sqrt(b*b+d*d)))))
            for h in range(2):
                m=2*j+h
                mu=phi+(1-2*h)*root
                center[m]=mu
                x=cos(mu)
                y=sin(mu)
                z=k[i,1,0]+k[i,1,1]*x+k[i,1,2]*y
                other=2*abs(z)
                grad=other*abs(d*x-b*y)/(2*max(1-z*z,1e-10))
                spread=min(1.,max(2e-5,width/sqrt(grad*grad+width)))
                tau[m]=tanh(spread/2)
        u=scalar[i]
        if u<fraction:
            chi=2*pi*u/fraction
        else:
            r=(u-fraction)*4/(1-fraction)
            m=min(3,int(r))
            chi=center[m]+2*atan(tau[m]*tan(pi*(r-m-.5)))
        density=fraction
        for j in range(4):
            v=sin((chi-center[j])/2)
            t=tau[j]
            # Wrapped Cauchy density relative to 1/(2 pi).
            density+=(1-fraction)*.25*t/(t*t+(1-t*t)*v*v)
        samples[i]=chi
        ratio[i]=1/density
    return samples,ratio


def proposal(e,E,vhat,u,sight,sign=-1,width=.015):
    radial=sign*e*np.sin(E)/np.sqrt(1-(e*np.cos(E))**2)
    perp=np.sqrt(1-radial**2)
    p=unit(np.column_stack((-vhat[:,1],vhat[:,0],np.zeros(len(e)))))
    q=np.cross(vhat,p)
    obs=np.stack([sight,np.array([0.,0.,1.])],axis=1)
    coeff=np.stack([(vhat @ obs)*radial[:,None],(p @ obs)*perp[:,None],
                    (q @ obs)*perp[:,None]],axis=-1)
    return make_proposal(coeff,u,width)


def check(width=.015):
    # Compare expectations with an independent uniform circle rule.
    n=1<<17
    u=(np.arange(n)+.5)/n
    rng=np.random.Generator(np.random.PCG64(416))
    worst=0
    for i in range(10):
        sight=unit(rng.normal(size=3))
        v=unit(rng.normal(size=3))
        a,w=proposal(np.full(n,rng.random()*.98),np.full(n,rng.random()*2*pi),
                     np.broadcast_to(v,(n,3)),u,sight,width=width)
        assert w.max()<=5
        for order in (0,1,2,3,6):
            err=abs(np.mean(w*np.exp(1j*order*a))-(order==0))
            worst=max(worst,err)
    print("angular normalization and harmonics",worst)
    assert worst<.0005


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--power",type=int,default=17)
    parser.add_argument("--count",type=int,default=8)
    parser.add_argument("--start",type=int,default=150)
    parser.add_argument("--grid",nargs=3,type=int,default=[3,6,2])
    parser.add_argument("--width",type=float,default=.015)
    a=parser.parse_args()
    check(a.width)
    a.out.mkdir(parents=True,exist_ok=False)
    widths=[np.sqrt(.05**2/2-STEP**2/6),.05/np.sqrt(2),.05]
    def tilted(*args):
        return proposal(*args,width=a.width)
    compute(catalog(a.input),Grid(*a.grid),a.power,a.count,a.out,
            variants=("geo_z_code","geo_z_05","geo_z_005"),
            widths=widths,start=a.start,settings=lambda r:{"marginal_mass":True,"angle_sampler":tilted})
