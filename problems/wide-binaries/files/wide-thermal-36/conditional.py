"""Independent likelihood and single-system posterior CDF checks.
Uses explicit mass, a different integration proposal and incomplete beta integrals.
"""
from math import sqrt,pi,log,exp
from pathlib import Path
import argparse
import numpy as np
from scipy.special import ndtri,betainc
from scipy.stats import qmc
from scipy.integrate import cumulative_trapezoid
from numba import njit

from orbit_data import E_LOW,E_HIGH,MASS,inputs,write,rows

LN10=log(10.)


def propose(r,power,batch):
    # Use independent normal coordinates, with one axis along the local
    # direction of falling v^2 / M. Tilt that coordinate for low-gravity tails.
    seq=np.random.SeedSequence([87171,batch,r.i]).generate_state(1)[0]
    u=qmc.Sobol(6,seed=int(seq),scramble=True).random_base2(power)
    u=np.clip(u,1e-14,1-1e-14)
    unit=np.r_[-2*r.y*r.sigma/np.dot(r.y,r.y),MASS*LN10]
    unit/=np.linalg.norm(unit)
    shift=np.array([0.,2.5,5.,7.5,10.])
    odds=np.array([.6,.2,.1,.07,.03])
    s=shift[np.searchsorted(odds.cumsum(),u[:,0])]
    draw=ndtri(u[:,1:5])+s[:,None]*unit[None,:]
    d=draw @ unit
    weight=1./(np.exp(d[:,None]*shift-.5*shift**2) @ odds)
    m=np.power(10.,MASS*draw[:,3])
    v=(r.y+r.sigma*draw[:,:3])/r.vc
    # Sample depth through a mixture of uniform cosine and observed normal.
    # For l=z/sqrt(1-z^2), dz/dl=(1+l^2)^(-3/2).
    t=u[:,5]
    z=np.empty(len(u))
    mask=t<.5
    z[mask]=4*t[mask]-1
    ell=r.ell+r.width*ndtri(np.clip(2*t[~mask]-1,1e-14,1-1e-14))
    z[~mask]=ell/np.hypot(1.,ell)
    p=np.sqrt(1-z*z)
    value=np.exp(-.5*((z/p-r.ell)/r.width)**2)
    weight*=value/(.5+value/(sqrt(2*pi)*r.width*p**3))
    speed=np.linalg.norm(v,axis=1)
    angles=[]
    for direction in (1.,-1.):
        h=np.column_stack((p*r.sky[0]*direction,p*r.sky[1]*direction,z))
        angles.append(np.sum(np.cross(h,v/speed[:,None])**2,axis=1))
    return np.column_stack((speed**2/(m*p),weight/speed**3,*angles))


def cdf(data,test):
    # At a velocity draw, integration over Gamma reduces to the mass of
    # a Beta(3/2,5/2) variate in intervals obtained from the eccentricity bounds.
    base,weight,first,second=data.T
    out=np.zeros(len(test)+1)
    fsmall=base*.01
    cuts=base[:,None]*10.**(-2*np.r_[test,-1.])
    for sin2 in (first,second):
        s=np.maximum(sin2,1.e-30)
        span=np.sqrt(np.maximum(0.,1-(1-E_HIGH**2)/s))
        hole=np.sqrt(np.maximum(0.,1-(1-E_LOW**2)/s))
        # Accumulate posterior mass ABOVE each requested Gamma, then complement.
        for lo,hi in [(1-span,1-hole),(1+hole,1+span)]:
            left=np.maximum(lo,fsmall)
            ok=left<hi
            a=left[ok]
            b=np.maximum(a[:,None],np.minimum(cuts[ok],hi[ok,None]))
            part=betainc(1.5,2.5,b/2)-betainc(1.5,2.5,a/2)[:,None]
            out+=weight[ok] @ part
    return out


@njit
def pointwise(data,multipliers):
    # Shifted normal densities already account for the Gaussian error integral.
    a=np.zeros(len(multipliers))
    for i in range(len(data)):
        base,w,q1,q2=data[i]
        j0=np.searchsorted(multipliers,base/2.)
        for j in range(j0,len(a)):
            f=base/multipliers[j]
            # e^2 = (1-F)^2 + F(2-F) cos^2(delta)
            term=f*(2-f)
            if term<=0:
                continue
            e1=1-term*q1
            e2=1-term*q2
            sides=int(E_LOW**2<e1<E_HIGH**2)+int(E_LOW**2<e2<E_HIGH**2)
            a[j]+=sides*w*(term*sqrt(term))
    return a/len(data)


def direct(like,t,ids):
    q=np.sum(np.log(np.maximum(like[np.asarray(ids)-1],1.e-275)),axis=0)
    prob=np.exp(q-q.max())
    f=cumulative_trapezoid(prob,t,initial=0.)
    f/=f[-1]
    return np.r_[np.interp([.16,.5,.84],f,t),np.interp(0.,t,f)]


def main(root,reference,dest,batches,power):
    dest.mkdir(parents=True,exist_ok=True)
    data,groups=inputs(root)
    q={int(row["id"]):row for row in rows(reference/"local_summary.csv") if row["model"]=="axis"}
    t=np.linspace(-.20,.50,701)
    g=np.power(10.,2*t)
    both=set(groups["st"])|set(groups["v5"])
    post=np.zeros((batches,len(data),len(t)))
    checks=[]
    for i,r in enumerate(data):
        test=[float(q[r.i][key]) for key in ("q16","median","q84")]
        vals=np.zeros((batches,4))
        for j in range(batches):
            sample=propose(r,power,j)
            vals[j]=cdf(sample,test)
            if r.i in both:
                post[j,i]=pointwise(sample,g)
        f=1-vals[:,:-1].sum(axis=0)/vals[:,-1].sum()
        sd=np.std(1-vals[:,:-1]/vals[:,[-1]],axis=0,ddof=1)/sqrt(batches)
        checks.append([r.i,*test,*f,*sd])
        if i%10==0:
            print("Checked",i+1,"of",len(data),flush=True)
    comp=[]
    for key,ids in groups.items():
        result=direct(post.mean(axis=0),t,ids)
        batch=np.asarray([direct(v,t,ids) for v in post])
        err=batch.std(axis=0,ddof=1)/sqrt(batches)
        comp.append([key,*result,*err,batch[:,1].min(),batch[:,1].max()])
        print(key,result,err)
    write(dest/"conditional.csv","id target16 target50 target84 implied16 implied50 implied84 "
          "se16 se50 se84",checks)
    write(dest/"pointwise.csv","selection q16 median q84 prob_below_zero se16 se50 se84 se_prob "
          "batch_min batch_max",comp)
    print("max deviations from CDF",np.max(abs(np.asarray(checks)[:,4:7]-[.16,.5,.84]),axis=0))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for param in ("root","reference","dest"):
        p.add_argument(param,type=Path)
    p.add_argument("--batches",type=int,default=8)
    p.add_argument("--power",type=int,default=15)
    main(**vars(p.parse_args()))
