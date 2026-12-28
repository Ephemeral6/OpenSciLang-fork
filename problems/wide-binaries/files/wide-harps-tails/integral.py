"""Rao-Blackwell check without computing either periapsis or anomaly angles."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtri,betainc
from scipy.stats import qmc
from states import IDS,problem,write,rows,LEVELS


def integral(x):
    # F=1-cos(theta) turns the density into 2 sin^2(theta)(1+cos(theta))/pi.
    c=1.-np.clip(x,0.,2.)
    s=np.sqrt(np.maximum(0.,(1.-c)*(1.+c)))
    return (np.arctan2(s,c)-s*c+(2./3.)*s**3)/np.pi


def quadrature(r,batch,power,med):
    seed=np.random.SeedSequence([24032,batch,r.i]).generate_state(1)[0]
    u=qmc.Sobol(5,scramble=True,seed=int(seed)).random_base2(power)
    u=u.clip(1e-14,1-1e-14)
    # Equal mixture of uniform Z and a distribution uniform in sqrt(1-|Z|).
    t=2*u[:,0]-1
    a=np.abs(t)
    z=np.sign(t)*np.where(a<.5,2*a,1.-(2*a-1)**2)
    p=np.sqrt(1-z*z)
    proposal=.5+.25/np.sqrt(1-abs(z))
    m=.021*ndtri(u[:,1])
    v=r.y+r.sigma*ndtri(u[:,2:])
    speed=np.linalg.norm(v,axis=1)
    ratio=(speed/r.vc)**2*10.**(-m)/p
    w=(r.vc/speed)**3*np.exp(-.5*((z/p-r.ell)/r.width)**2)*(abs(m)<1.)/proposal
    vx,vy,vz=(v/speed[:,None]).T
    ux,uy=r.sky
    result=np.zeros((3,8))
    for sign in (1,-1):
        c=sign*p*(ux*vx+uy*vy)+z*vz
        sector=(z*vx-sign*p*ux*vz<0)
        sector&=sign*(ux*vy-uy*vx)*(1 if r.i==17 else -1)>0
        sel=sector&(z<0)&(sign>0)
        floor=0.*z
        if r.i==17:
            # E_z<0 and Z<0 imply F>Z/(Z-c*vhat_z), negative denominator.
            sel&=(c<0)&(z-c*vz<0)
            floor[sel]=z[sel]/(z[sel]-c[sel]*vz[sel])
        else:
            sel&=(c>0)
        sin2=(p*sign*uy*vz-z*vy)**2+(z*vx-p*sign*ux*vz)**2+(p*(ux*vy-uy*vx))**2
        wide=np.sqrt(np.maximum(0.,1-(1-.999**2)/np.maximum(sin2,1.e-20)))
        hole=np.sqrt(np.maximum(0.,1-(1-.001**2)/np.maximum(sin2,1.e-20)))
        for left,right in ((1-wide,1-hole),(1+hole,1+wide)):
            l=np.maximum(.01*ratio,left)
            h=np.minimum(100.*ratio,right)
            for g,mask in enumerate((np.ones(len(t),bool),sector,sel)):
                if g==2:
                    l=np.maximum(l,floor)
                valid=mask&(h>l)
                if not valid.any():
                    continue
                lo,hi,y,base=l[valid],h[valid],w[valid],ratio[valid]
                lower=integral(lo)
                def below(bound):
                    return integral(np.maximum(lo,np.minimum(hi,bound)))-lower
                s=below(base)
                mass=integral(hi)-lower
                # Row 2 is one of four angle copies. Each projected sign has prior 1/2.
                factor=(.125 if g==2 else .5)/len(w)
                parts=[mass,s,below(base*10.**(-.04)),below(base*10.**(-.20)),
                       below(base*10.**(-2.*med[g])),s*(p[valid]<.2),below(np.minimum(base,.10)),s*p[valid]]
                result[g]+=factor*np.array([y @ a for a in parts])
    return result


def tests():
    z=np.linspace(0,2,8193)
    ref=betainc(1.5,2.5,z/2)
    err=np.max(abs(integral(z)-ref))
    sign=np.max(abs(integral(z)-1+integral(2-z)))
    assert err<1e-13 and sign>.4
    # At F=1 the s^3 term is nonzero. Omitting it gives a symmetric CDF.
    assert abs(integral(1.)-.5-2/(3*np.pi))<1e-14
    return [["beta_cdf_max_abs",err],["wrong_symmetry_max_abs",sign]]


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    write(out/"integral_tests.csv","test value",tests())
    raw=[]
    results=[]
    direct=rows(out/"summary.csv")
    for i in IDS:
        r,grid,d=problem(root,i)
        names=["full","inclination","geometry"]
        med=[float(next(t["q50"] for t in direct if int(t["pilot"])==i and t["sample"]==name))
             for name in names]
        a=np.array([quadrature(r,k,17,med) for k in range(12)])
        y=a.mean(axis=0)
        den=np.array([0,0,0,0,0,1,1,1])
        q=y/y[:,den]
        q[:,0]=y[:,0]/y[0,0]
        blocks=a/a[:,:,den]
        blocks[:,:,0]=a[:,:,0]/a[:,0:1,0]
        se=blocks.std(axis=0,ddof=1)/np.sqrt(len(a))
        for g,name in enumerate(names):
            results.append([i,name,med[g],*q[g],*se[g]])
            raw.extend([i,name,k,*z[g]] for k,z in enumerate(blocks))
            print(i,name,"survival",q[g],"se",se[g],flush=True)
    keys="weight_fraction p0 p02 p10 prob_ge_direct_median P_lt_02_at_0 F_lt_010_at_0 mean_P_at_0"
    write(out/"integrated.csv","pilot sample direct_median "+keys+" "+" ".join("se_"+k for k in keys.split()),results)
    write(out/"quadrature.csv","pilot sample batch "+keys,raw)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
