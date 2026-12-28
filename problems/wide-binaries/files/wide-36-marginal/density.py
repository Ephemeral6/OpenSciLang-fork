"""Per-system likelihood curves in natural log gamma by importance transport."""
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from numba import njit
from scipy.special import ndtri,logsumexp
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import cumulative_trapezoid

from latent import AU,Grid,draws,uniforms,catalog

CASES=("bpl_code","bpl_05","bpl_005","bpl_limit","box_limit","geo_n",
       "geo_z","geo_z_code","geo_z_05","geo_z_005")
RANGE=2*np.log(10.)
STEP=RANGE/320
CENTERS=STEP*np.arange(-352,353)
GRID=CENTERS[32:-32]
assert abs(GRID[-1]-RANGE)<1e-13


def locations(r,z,variants=CASES):
    h,pn,pz,R,weight,a,j,b,u=z
    scale=r.s/(5000*AU)
    g=h/pn
    A=1/(R*pn)
    def bpl(ratio):
        return (1+scale*ratio)**(-.6)*((ratio>=np.exp(-1))&(ratio<=np.exp(2.5)))
    def precise(f):
        t=1+f*ndtri(u)
        assert t.min()>0
        return g*t,bpl(A*t)/t
    def wide():
        axis=np.exp(-1+3.5*u)
        return h*R*axis,bpl(axis)*np.exp(-.5*((axis*R*pn-1)/r.code)**2)
    def geometric(f):
        return h/pz,np.exp(-.5*((pn/pz-1)/f)**2)
    rules={"bpl_code":wide,"bpl_05":lambda:precise(.05),"bpl_005":lambda:precise(.005),
           "bpl_limit":lambda:(g,bpl(A)),
           "box_limit":lambda:(g,((A>=np.exp(-1))&(A<=np.exp(2.5))).astype(float)),
           "geo_n":lambda:(g,np.ones_like(h)),"geo_z":lambda:(h/pz,np.ones_like(h)),
           "geo_z_code":lambda:geometric(r.code),"geo_z_05":lambda:geometric(.05),
           "geo_z_005":lambda:geometric(.005)}
    x,y=zip(*(rules[k]() for k in variants))
    offsets=np.ascontiguousarray(((np.log(np.asarray(x))-CENTERS[0])/STEP).T)
    values=np.ascontiguousarray((np.asarray(y)*weight).T)
    return offsets,values


@njit
def accumulate(index,value,a,p,r,n_bins):
    # Linear interpolation onto a regular log-gamma grid.
    n,models=value.shape
    npar=a.shape[1]*p.shape[1]*r.shape[1]
    hist=np.zeros((models,n_bins,npar))
    w=np.empty(npar)
    for i in range(n):
        loc=0
        for x in range(a.shape[1]):
            for y in range(p.shape[1]):
                ax=a[i,x]*p[i,y]
                for z in range(r.shape[1]):
                    w[loc]=ax*r[i,z]
                    loc+=1
        for m in range(models):
            u=index[i,m]
            if value[i,m]<=0 or u<0 or u>=n_bins-1:
                continue
            j=int(u)
            right=(u-j)*value[i,m]
            left=value[i,m]-right
            for k in range(npar):
                hist[m,j,k]+=w[k]*left
                hist[m,j+1,k]+=w[k]*right
    return hist


def histogram(r,grid,u,variants=CASES,**options):
    z=draws(r,grid,u,**options)
    index,value=locations(r,z,variants)
    return accumulate(index,value,*z[5:8],len(CENTERS))


def log_curves(hist,width):
    # Kernel standard deviation in ln(gamma). Histogram has padding on each side.
    assert width*5<32*STEP
    curve=gaussian_filter1d(hist,width/STEP,axis=-2,mode="constant",truncate=5.)
    return np.log(np.maximum(curve[...,32:-32,:],1e-250))


def posterior(loglike,grid,details=False):
    # The same nuisance nodes apply across the sample. Multiply all system
    # likelihoods before integrating over the hyperprior.
    weights=grid.weights.ravel()
    work=loglike+np.log(weights)
    marginal=logsumexp(work,axis=-1)
    curve=np.exp(marginal-np.max(marginal,axis=-1,keepdims=True))
    curve/=np.trapz(curve,GRID,axis=-1)[...,None]
    if not details:
        return curve
    joint=np.exp(work-np.max(work,axis=(-1,-2),keepdims=True))
    h=np.trapz(joint,GRID,axis=-2)
    h/=h.sum(axis=-1,keepdims=True)
    return curve,h.reshape(*h.shape[:-1],*grid.weights.shape)


def stats(curve):
    out=[]
    for vec in curve:
        cdf=cumulative_trapezoid(vec,GRID,initial=0)
        q=np.exp(np.interp([.025,.16,.5,.84,.975],cdf,GRID))
        low,high=np.interp(np.log([.2,5]),GRID,cdf)
        out.append([*q,cdf[len(GRID)//2],low+1-high])
    return np.array(out)


def batch(r,grid,power,seed,variants=CASES,**options):
    u=uniforms(power,seed)
    # Split a large net into contiguous pieces only to limit working memory.
    # Keep each scrambled net intact as the unit for numerical uncertainty.
    h=histogram(r,grid,u[:131072],variants,**options)
    for start in range(131072,len(u),131072):
        h+=histogram(r,grid,u[start:start+131072],variants,**options)
    return grid.reduce(h,r)


def seeds(number,pair):
    return int(np.random.SeedSequence([4317,number,pair]).generate_state(1)[0])


def benchmark(root,power,number):
    grid=Grid()
    loglike=np.zeros((len(CASES),len(GRID),grid.h))
    t=perf_counter()
    for j,r in enumerate(catalog(root)):
        h=batch(r,grid,power,seeds(number,r.i))
        loglike+=log_curves(h,.045)
        if j in [0,5,20,35]:
            print(j+1,"systems",round(perf_counter()-t,2),"seconds",flush=True)
    for case,row in zip(CASES,stats(posterior(loglike,grid))):
        print(case,np.round(row,4))


if __name__=="__main__":
    benchmark(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
