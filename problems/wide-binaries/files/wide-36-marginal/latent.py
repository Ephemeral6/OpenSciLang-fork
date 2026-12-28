"""Change variables from the velocity scale and orientation to velocity error.
All input rows, constants and coordinate conventions are pinned in the companion
catalog audit. This implementation does not run an external inference package.
"""
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_hermitenorm,roots_legendre,ndtri,stdtrit
from scipy.stats import qmc

BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/"wide-36-geometry"))
from tables import G,SUN,K,AU,catalog,save


def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def normal_grid(n,half=False):
    x,w=roots_hermitenorm(2*n if half else n)
    if half:
        x,w=x[n:],w[n:]
    return x,w/w.sum()


@dataclass
class Grid:
    na:int=3
    nj:int=6
    nr:int=2

    def __post_init__(self):
        self.z,self.za=normal_grid(self.na)
        j,w=roots_legendre(self.nj)
        j=2.5*(j+1)
        self.pm=.05*j
        w*=np.exp(-.5*j*j)
        self.zj=w/w.sum()
        r,self.zr=normal_grid(self.nr,True)
        self.rv=10*r
        self.weights=self.za[:,None,None]*self.zj[None,:,None]*self.zr[None,None,:]
        self.h=self.weights.size
        assert abs(self.weights.sum()-1)<1e-12

    def reduce(self,likelihood,record):
        # Only system 5 is in the 1000-3000 au bin. Its exponent is
        # independent of the other 35. Integrate it before multiplying.
        if record.s/AU<3000:
            assert record.i==5
            shape=likelihood.shape
            cube=likelihood.reshape(*shape[:-1],self.na,self.nj*self.nr)
            small=np.einsum("...aj,a->...j",cube,self.za)
            return np.broadcast_to(small[...,None,:],cube.shape).reshape(shape)
        return likelihood


def transform(r):
    # Data coordinates (K*d*Delta_mu_E, K*d*Delta_mu_N, Delta_RV) in m/s.
    # Predicted y = L v_orbit + T v_sys in the signed conventions of the code.
    A,B=r.basis.copy()
    A[:2]*=r.d/r.dist[0]
    B[:2]*=r.d/r.dist[1]
    A[1:]*=-1
    B[1:]*=-1
    return A,B,A-B


def solve(A,B,mfrac,w):
    # L=(1-mfrac)*A+mfrac*B. Explicit Cramer inverse by rows.
    rows=[A[i]+mfrac[:,None]*(B[i]-A[i]) for i in range(3)]
    a,b,c=rows
    x,y,z=np.cross(b,c),np.cross(c,a),np.cross(a,b)
    det=np.einsum("ij,ij->i",a,x)
    assert np.min(abs(det))>.8
    v=(w[:,0,None]*x+w[:,1,None]*y+w[:,2,None]*z)/det[:,None]
    return v,abs(det)


def angle(e,E,vhat,chi,sign=-1):
    z=e*np.cos(E)
    inv=1/np.sqrt(1-z*z)
    radial=sign*e*np.sin(E)*inv
    tangential=np.sqrt(1-e*e)*inv
    first=unit(np.column_stack((-vhat[:,1],vhat[:,0],np.zeros(len(e)))))
    second=np.cross(vhat,first)
    rhat=radial[:,None]*vhat+tangential[:,None]*(np.cos(chi)[:,None]*first+np.sin(chi)[:,None]*second)
    return rhat,1-z,1+z


def pm_proposal(u,a,b,scale,nodes):
    # Axis-isotropic conditional PM noise. Sum of three two-dimensional
    # normals used as a proposal only, not as the model jitter prior.
    jit=np.array([0.,.055,.14])
    fractions=np.array([.30,.50,.20])
    variances=scale**2+jit**2
    R=np.sqrt(variances[np.searchsorted(fractions.cumsum(),u)])
    pm=np.column_stack([R*a,R*b])
    d2=(pm*pm).sum(axis=1)
    def densities(v):
        return np.exp(-.5*d2[:,None]/v)/v
    ref=densities(variances) @ fractions
    ratio=densities(scale**2+nodes**2)/ref[:,None]
    return pm,ratio


def t_ratio(resid,var,base):
    # Ratios of t_5 densities at the observed residual, by scale squared.
    q=resid[:,None]**2/5
    return np.sqrt(base/var)*((1+q/base)/(1+q/var))**3


def eccentric(u,alpha,grid):
    # The public code CLIPS rather than truncates. Tail mass is an atom.
    a0=1+alpha
    aa=np.maximum(a0+.2*grid.z,.1)
    e=np.minimum(u**(1/a0),.98)
    ratio=aa/a0*e[:,None]**(aa-a0)
    ratio[e==.98]=(1-.98**aa)/(1-.98**a0)
    return e,ratio


def uniforms(power,seed):
    x=qmc.Sobol(13,scramble=True,seed=int(seed)).random_base2(power)
    return np.clip(x,1e-14,1-1e-14)


def draws(record,grid,u,mass=None,velocity=None,pmerr=None,orientation_sign=-1,
          marginal_mass=False,angle_sampler=None):
    n=len(u)
    r=record
    # 2 masses, 3 systemic components, 2 PM deviates, 1 RV deviate,
    # 1 PM scale mixture, eccentricity, eccentric anomaly, rotation, axis draw.
    z=ndtri(u[:,:7])
    m=r.mass if mass is None else mass
    if marginal_mass:
        # Condition on the contrast. The missing common mode is integrated
        # analytically by a Gaussian convolution in log gamma.
        dz=.05/np.sqrt(2)*z[:,0]
        pair=m[None,:]*np.exp(np.column_stack((dz,-dz)))
    else:
        pair=m[None,:]*np.exp(.05*z[:,:2])
    total=pair.sum(axis=1)
    frac=pair[:,0]/total
    systemic=30000*z[:,2:5]
    pm,j=pm_proposal(u[:,8],z[:,5],z[:,6],r.pmcode if pmerr is None else pmerr,grid.pm)
    mu,vr,sigma=(r.pm,r.rv,r.rverr) if velocity is None else velocity
    var=(1000*sigma)**2+40**2
    base=var+12**2
    rv=np.sqrt(base)*stdtrit(5,u[:,7])
    b=t_ratio(rv,var+grid.rv**2,base)
    A,B,T=transform(r)
    w=np.column_stack(((mu-pm)*(K*r.d),1000*vr-rv))-systemic @ T.T
    v,det=solve(A,B,frac,w)
    speed=np.linalg.norm(v,axis=1)
    e,a=eccentric(u[:,9],1.0 if r.s/AU<3000 else 1.2,grid)
    E=u[:,10]*(2*np.pi)
    vhat=v/speed[:,None]
    if angle_sampler is None:
        chi=u[:,11]*(2*np.pi)
        ratio=1.
    else:
        chi,ratio=angle_sampler(e,E,vhat,u[:,11],r.basis[0,2],orientation_sign)
    rhat,R,F=angle(e,E,vhat,chi,orientation_sign)
    pn=np.linalg.norm(np.cross(rhat,r.basis[0,2]),axis=1)
    pz=np.maximum(np.hypot(rhat[:,0],rhat[:,1]),1e-6)
    h=speed**2*r.s/(G*SUN*total*F)
    # Constants independent of both gamma and shared nuisance parameters cancel.
    weight=R*(300/speed)**3/det*ratio
    assert np.all(np.isfinite(h)) and np.min(h)>0 and np.min(pn)>0
    return h,pn,pz,R,weight,a,j,b,u[:,12]
