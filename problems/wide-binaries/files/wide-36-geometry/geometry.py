"""Isotropic audit of a two-axis deprojection, without fitting gravity."""
from math import pi,sin,cos,radians,atan2,sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_legendre
from scipy.stats import qmc

from tables import catalog,key,save,AU


class Distribution:
    def __init__(self,n=256):
        u,w=roots_legendre(n)
        self.squared=np.sin((u+1)*pi/4)**2
        self.w=w/2
        self.y=5*(u+1)
        self.yw=5*w*self.y*np.exp(-self.y**2/2)

    def upper(self,t,k):
        # P(ratio > t), t >= 1. k is sine of angle between the two axes.
        t=np.asarray(t,dtype=float)
        assert np.all(t>=1.) and 0<=k<=1.
        if not k:
            return np.zeros_like(t)
        h=(t-1)*(t+1)
        p=(np.hypot(h,2*t*k)+h)/2
        # The other eigenvalue is -m. Evaluate m via the determinant.
        r=((k*t)/p)**2
        # If the axis of the positive eigenvalue has direction cosine x,
        # (1-x^2)(p+m*cos^2(phi)) < m on this tail.
        a=r[...,None]/(1+r[...,None]*self.squared)
        return (1-np.sqrt(np.maximum(0.,1-a))) @ self.w

    def outside(self,x,k):
        x=np.asarray(x,dtype=float)
        left=x<1
        t=np.divide(1.,1-x,out=np.ones_like(x),where=left)
        return self.upper(1+x,k)+np.where(left,self.upper(t,k),0.)

    def likelihood(self,f,k):
        # E exp[-(R-1)^2/(2f^2)]. Weight beyond y=10 is at most exp(-50).
        return 1-self.yw @ self.outside(f*self.y,k)

    def central(self,k):
        if k==0:
            return 1.,1.
        a,b=1.,16.
        assert self.upper(b,k)<.05
        for _ in range(50):
            m=(a+b)/2
            if self.upper(m,k)>.05:
                a=m
            else:
                b=m
        return 1/a,a


def first_pass(pairs,d):
    values=[]
    for r in pairs:
        k=cos(radians(float(r.gaia["dec_a"])))
        changes=[]
        for f in (r.code,.05,.005):
            val=d.likelihood(f,k)
            ess=val**2/d.likelihood(f/sqrt(2),k)
            changes.extend([val,ess])
        lower,upper=d.central(k)
        values.append([r.i,k,lower,upper,d.outside(.05,k),d.outside(.005,k),
                       d.outside(r.code,k),*changes])
    return np.array(values)


def control():
    d=Distribution()
    assert d.outside(.05,0)==0 and d.likelihood(.05,0)==1
    assert abs(d.upper(1,1)-.5)<1e-12
    assert abs(d.upper(1,.4)-.5)<1e-12
    # At sight line x and direction (.6,0,.8), D_n/D_z=4/3.
    r=np.array([.6,0,.8])
    z=np.array([0.,0.,1.])
    x=np.array([1.,0.,0.])
    def factor(a,b):
        return np.linalg.norm(np.cross(a,b))
    assert abs(factor(r,x)/factor(r,z)-4/3)<1e-14
    # Rotate both vectors. The true projection stays equal, the z factor changes.
    rot=np.array([[0.,0.,1.],[0.,1.,0.],[-1.,0.,0.]])
    assert abs(factor(rot @ r,rot @ x)-factor(r,x))<1e-14
    assert abs(factor(rot @ r,rot @ x)/factor(rot @ r,z)-1)<1e-14
    print("axis, unit and rigid rotation controls passed")


def monte_carlo(pairs):
    # Reconstruct Rz(Omega) Rx(i) times the in-plane unit vector.
    sight=np.vstack([r.basis[0,2] for r in pairs])
    batches=[]
    for seed in range(1510,1526):
        a,b,c=qmc.Sobol(3,scramble=True,seed=seed).random_base2(16).T
        angle=2*pi*a
        node=2*pi*b
        ci=2*c-1
        x,y=np.cos(angle),np.sin(angle)
        r=np.column_stack([x*np.cos(node)-y*ci*np.sin(node),x*np.sin(node)+y*ci*np.cos(node),
                           y*np.sqrt(1-ci**2)])
        den=np.maximum(1e-6,np.hypot(x,ci*y))
        proj=np.sqrt(np.maximum(0,1-(r @ sight.T)**2))
        off=proj/den[:,None]
        # Use a separate pair of local tangent coordinates for the same-axis check.
        loc=np.empty_like(proj)
        for j,record in enumerate(pairs):
            east,north=record.basis[0,:2] @ r.T
            loc[:,j]=np.hypot(east,north)
        assert np.min(loc)>1e-6 and np.max(abs(proj/loc-1))<1e-7
        batches.append(np.mean(abs(off-1)>.05,axis=0))
    return np.array(batches)


def main(root,out):
    control()
    pairs=catalog(root)
    out.mkdir(exist_ok=False,parents=True)
    rows=[]
    for r in pairs:
        pmind=np.linalg.norm(r.pmerr,axis=1)
        raw=float(r.raw["vr[km/s]"])
        correct=float(r.corrected["vr[km/s]"])
        for t in [r.raw,r.corrected]:
            assert abs(float(t["vr[km/s]"])-float(t["RV_A[km/s]"])+float(t["RV_B[km/s]"]))<1e-10
        rows.append([r.i,*key(r.clean),r.d,r.sd,r.angle,r.s/AU,r.frac,r.code,r.propagated,
                     r.code/r.propagated,r.angle/r.great-1,r.pmcode,*pmind,
                     int(not r.clean["mass_a"])+int(not r.clean["mass_b"]),
                     r.mass.sum(),r.archive_mass.sum(),r.flame.sum(),r.rv,raw,correct,r.rverr,
                     float(r.raw["vr_err[km/s]"]),float(r.corrected["vr_err[km/s]"])])
    save(out,"match","id gaia_a gaia_b distance_pc sigma_pc angle_rad s_au frac_physical frac_code "
         "frac_floor code_over_floor angle_relative pm_code pm_ind_ra pm_ind_dec "
         "mass_fills M_code M_archive M_flame_augmented vr_code vr_raw vr_corrected "
         "sigma_vr_code sigma_vr_raw sigma_vr_corrected",rows)
    a=first_pass(pairs,Distribution(256))
    b=first_pass(pairs,Distribution(512))
    diff=abs(a-b).max(axis=0)
    print("integration change",diff)
    c=monte_carlo(pairs)
    control_error=abs(c.mean(axis=0)-b[:,4])
    print("max orientation discrepancy",control_error.max())
    assert np.max(diff[2:7])<1e-9 and control_error.max()<.003
    save(out,"projection","id sin_axis_angle q05 q95 outside_5pct outside_halfpct outside_code "
         "weight_code ess_code weight_5pct ess_5pct weight_halfpct ess_halfpct "
         "sobol_5pct sobol_se",np.column_stack((b,c.mean(axis=0),c.std(axis=0,ddof=1)/4)))
    for i in range(2,b.shape[1]):
        print(i,"min med max mean",*np.round([*np.percentile(b[:,i],[0,50,100]),np.mean(b[:,i])],7))
    print("opposite RV convention",sum(abs(t.rv-float(t.raw["vr[km/s]"]))<1e-10 for t in pairs))
    print("mass changes",sum(np.any(t.mass!=t.archive_mass) for t in pairs))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
