"""Antithetic integration of the small nonzero width in projected separation.

Before convolution by the mass prior, T=s_model/s_A changes Gamma only by
translation, for the log-flat, unwindowed axis variant. The other T-dependent
factor is the depth likelihood divided by T. Use the common unshifted kernel
for a second-order expansion and for Gauss-Hermite checks.
"""
from pathlib import Path
from dataclasses import replace
from time import perf_counter
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import sqrt
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from numba import njit
from scipy.ndimage import convolve1d
from scipy.special import ndtri,ndtr
from setup_data import load,write
from thermal import nodes,probability,summaries,ll,scrambled,geometry
from orbit_data import MASS,LN,E_LOW,E_HIGH

A=1/LN
S=MASS/2
LO=1-E_HIGH**2
HI=1-E_LOW**2
TAGS=("delta","second","gh3","gh5","double_second","double_gh3")


@njit(nogil=True)
def raw(data,weights,inv,ratio):
    neg=-inv
    n=len(inv)
    out=np.zeros((len(weights),n))
    for i in range(len(data)):
        u,h,_,m,b=data[i]
        f0=ratio*u
        start=np.searchsorted(neg,-2./f0)
        if start>=n:
            continue
        v=ratio**1.5*h
        for j in range(start,n):
            f=f0*inv[j]
            if f>=2.:
                continue
            z=f*(2.-f)
            ok=int(LO<z*m<HI)+int(LO<z*b<HI)
            if not ok:
                continue
            y=(2.-f)*inv[j]
            p=.5*ok*y*sqrt(y)*v
            for k in range(len(weights)):
                out[k,j]+=weights[k,i]*p
    return out/len(data)


def mass_kernel(grid,delta,derivative=0):
    step=grid[1]-grid[0]
    half=int(np.ceil((8.3*S+abs(delta))/step))
    u=(np.arange(-half,half+1)*step-delta)/S
    v=np.exp(-u*u/2.)*step/(S*np.sqrt(2*np.pi))
    if derivative==1:
        return -v*u/S
    if derivative==2:
        return v*(u*u-1.)/S**2
    assert abs(v.sum()-1)<1e-11
    return v


def shifted(grid,v,d=0.,order=0):
    return convolve1d(v,mass_kernel(grid,d,order),mode="constant",cval=0.)


def one(view,x,pad,power,batch,u=None):
    r,ratio,f,cat=view
    if u is None:
        u=scrambled([240122,r.i,batch],power)
    v=(r.y+ndtri(u[:,:3])*r.sigma)/r.vc
    z=2*u[:,3]-1
    data=geometry(r,v,z)
    y=ratio*z/np.sqrt(1-z*z)
    a=-1.-y*(y-r.ell)/r.width**2
    b=a*a+1.-(y/r.width)**2
    def depth(t):
        return np.exp(-.5*((y*t-r.ell)/r.width)**2)/t
    w=depth(1.)
    weights=[w,w*a,w*b]
    plans={}
    for h,m in ((3,1),(5,1),(3,2)):
        t,gh=hermegauss(h)
        plans[h,m]=[]
        for xi,wi in zip(t,gh/np.sqrt(2*np.pi)):
            T=1.+xi*m*f
            if abs(xi)<1.e-12:
                pos=0
                T=1.
            else:
                pos=len(weights)
                weights.append(depth(T))
            plans[h,m].append((pos,wi,A*np.log(T)))
    g=raw(data,np.asarray(weights),np.exp(-LN*x),ratio)
    base=shifted(x,g[0])
    second=shifted(x,g[2])+A*shifted(x,g[0]-2*g[1],order=1)+A*A*shifted(x,g[0],order=2)
    def gh(key):
        return sum(rate*shifted(x,g[k],delta) for k,rate,delta in plans[key])
    result=np.array([base,base+.5*f*f*second,gh((3,1)),gh((5,1)),
                     base+2*f*f*second,gh((3,2))])
    # The local expansion need not be positive in remote tails.
    return result[:,pad:-pad]


def evaluate(view,x,pad,power,batch,split):
    r,ratio,f,cat=view
    if not split or r.i not in (3,6):
        return np.maximum(0.,one(view,x,pad,power,batch))
    index=2 if r.i==3 else 0
    if r.i==6:
        r=replace(r,y=r.y*[-1,1,1],sky=r.sky*[-1,1])
    cut=np.r_[0.,ndtr(np.arange(-6.,1.)),1.]
    val=0.
    for j,(a,b) in enumerate(zip(cut[:-1],cut[1:])):
        u=scrambled([240123,r.i,batch,j],power)
        u[:,index]=a+(b-a)*u[:,index]
        val+=(b-a)*one((r,ratio,f,cat),x,pad,power,batch,u)
    return np.maximum(0.,val)


def controls():
    x,pad=nodes(400)
    z=x[pad:-pad]
    y=np.exp(-.5*((x-.05)/.10)**2)
    dev=.037
    s=np.hypot(S,.10)
    f=(z-.05-dev)/s
    density=(.10/s)*np.exp(-.5*f*f)
    ref=[density,-density*f/s,density*(f*f-1.)/s**2]
    vals=[]
    for k in range(3):
        q=shifted(x,y,dev,k)[pad:-pad]
        err=np.max(abs(q-ref[k]))
        vals.append([k,err])
        assert err<1.e-8
    flip=np.max(abs(shifted(x,y,-dev)[pad:-pad]-density))
    assert flip>.2
    vals.append(["wrong_sign",flip])
    return vals


def main(root,out,workers,grid,power,batches,start,split):
    out.mkdir(parents=True,exist_ok=True)
    write(out/"width_controls.csv","derivative max_error",controls())
    views,groups=load(root)
    x,pad=nodes(grid)
    g=x[pad:-pad]
    def compute(row):
        return np.array([evaluate(row,x,pad,power,j,split) for j in range(start,start+batches)])
    begin=perf_counter()
    a=[compute(views[0])]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i,r in enumerate(pool.map(compute,views[1:]),2):
            a.append(r)
            if i%15==0:
                print("pairs",i,"seconds",round(perf_counter()-begin,1),flush=True)
    val=np.stack(a,axis=1)
    output=[]
    for key,ids in groups.items():
        b=val[:,np.array(ids)-1]
        def med(t):
            return summaries(probability(ll(t).sum(axis=-3),g),g)[...,0]
        mean=med(b.mean(axis=0))
        each=med(b)
        delta=each-each[:,:1]
        for i,name in enumerate(TAGS):
            output.append([key,name,mean[i],mean[i]-mean[0],np.std(delta[:,i],ddof=1)/np.sqrt(batches),
                           *delta[:,i]])
        print(key,"shifts",mean-mean[0])
    write(out/f"width{grid}.csv","group method median paired_difference paired_se "
          +" ".join(f"batch{j}" for j in range(start,start+batches)),output)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--grid",type=int,default=400)
    p.add_argument("--power",type=int,default=14)
    p.add_argument("--batches",type=int,default=6)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--split",action="store_true")
    main(**vars(p.parse_args()))
