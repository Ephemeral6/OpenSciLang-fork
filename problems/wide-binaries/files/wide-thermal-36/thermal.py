"""Collapsed thermal Kepler likelihood. Curves are per Gamma, not per multiplier."""
from math import sqrt,exp,log,pi
import numpy as np
from numba import njit
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtri
from scipy.stats import qmc
from scipy.integrate import cumulative_trapezoid

from orbit_data import LN,MASS,E_LOW,E_HIGH

METHODS=("axis","directed","reversed","untrimmed","no_depth","full_no_depth")


def nodes(count):
    # 'count' is the number of intervals per unit Gamma.
    pad=int(np.ceil(.1*count))
    g=np.arange(-count-pad,count+pad+1)/count
    return g,pad


def probability(t,x):
    val=np.exp(t-np.max(t,axis=-1,keepdims=True))
    return val/np.trapz(val,x,axis=-1)[...,None]


def summaries(p,x):
    s=cumulative_trapezoid(p,x,axis=-1,initial=0)
    assert np.max(abs(s[...,-1]-1))<1.e-9 and np.min(p)>=0
    def single(F):
        lo,a,b,m,c,d,hi=np.interp([.023,.025,.16,.5,.84,.975,.977],F,x)
        return [m,(m-lo)/2,(hi-m)/2,b,c,a,d,np.interp(0.,x,F),np.power(10.,2*m)]
    return np.array([single(F) for F in s.reshape(-1,len(x))]).reshape(*s.shape[:-1],9)


def aggregate(logv,x,indices):
    return probability(logv[np.asarray(indices)-1].sum(axis=0),x)


@njit
def kernel(samples,inv,limit_a,limit_b):
    # gamma = 1/inv. v in units of the Newtonian circular speed at s.
    # q = gamma * P.  k(v) = (2 - |v|^2/q)_+^1.5 / (pi^2 q^1.5)
    # Drop pi and other factors independent of Gamma from each likelihood.
    n=len(inv)
    out=np.zeros((5,n))
    neg=-inv
    for t in range(len(samples)):
        b,h,w,forward,backward=samples[t]
        # Skip gamma below minimum allowed by total speed at this orientation.
        start=np.searchsorted(neg,-2/b)
        for j in range(start,n):
            f=b*inv[j]
            if f>=2.:
                continue
            u=(2.-f)*inv[j]
            k=u*sqrt(u)*h
            kw=k*w
            out[2,j]+=kw
            out[4,j]+=k
            prod=f*(2.-f)
            ok1=limit_a<prod*forward<limit_b
            ok2=limit_a<prod*backward<limit_b
            if ok1:
                out[0,j]+=kw
                out[3,j]+=.5*k
            if ok2:
                out[1,j]+=kw
                out[3,j]+=.5*k
    return out/len(samples)


def geometry(r,v,z):
    # z is the signed line-of-sight cosine, and plus/minus are the two
    # directions of the projected axis compatible with principal arctan.
    p=np.sqrt(1-z*z)
    w=np.exp(-.5*((z/p-r.ell)/r.width)**2)
    speed2=(v*v).sum(axis=1)
    along=p*(v[:,0]*r.sky[0]+v[:,1]*r.sky[1])
    deep=z*v[:,2]
    cos1=(deep+along)**2/speed2
    cos2=(deep-along)**2/speed2
    assert max(cos1.max(),cos2.max())<1+1e-12 and speed2.min()>0
    return np.column_stack((speed2/p,p**(-1.5),w,1.-cos1,1.-cos2))


def scrambled(seed,power,dim=4):
    s=np.random.SeedSequence(list(seed)).generate_state(1)[0]
    u=qmc.Sobol(dim,scramble=True,seed=int(s)).random_base2(power)
    return np.clip(u,1e-14,1-1e-14)


def one(r,grid,pad,u):
    v=(r.y+ndtri(u[:,:3])*r.sigma)/r.vc
    z=2*u[:,3]-1
    samples=geometry(r,v,z)
    raw=kernel(samples,np.exp(-LN*grid),1-E_HIGH**2,1-E_LOW**2)
    # Log10 mass multiplies gravity. Its Gaussian convolution shifts Gamma
    # by half that log-mass perturbation. Zero beyond 8 SD is negligible.
    pdf=gaussian_filter1d(raw,.5*MASS/(grid[1]-grid[0]),axis=-1,mode="constant",truncate=8.)
    v=pdf[:,pad:-pad]
    return np.vstack([.5*(v[0]+v[1]),v])


def ll(a):
    return np.log(np.maximum(a,1.e-280))
