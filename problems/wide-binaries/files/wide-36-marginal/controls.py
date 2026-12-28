"""Check normalization, transforms, sign conventions, solver error, and known density."""
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import ndtri
from scipy.stats import qmc

from latent import Grid,uniforms,catalog,transform,solve,draws,K
from density import CASES,GRID,CENTERS,STEP,locations,accumulate,log_curves,stats


def toy():
    # Uniform orientation, speed sqrt(gamma), observation (1,0,0) and 3D
    # isotropic Gaussian error. Analytic marginal from a uniform cosine.
    sigma=.16
    v=np.exp(GRID/2)
    truth=np.exp(-.5*((v-1)/sigma)**2)*(-np.expm1(-2*v/sigma**2))/(2*v/sigma**2)
    truth/=np.trapz(truth,GRID)
    xyz=sigma*ndtri(qmc.Sobol(3,scramble=True,seed=82).random_base2(19))
    xyz[:,0]+=1
    speed=np.linalg.norm(xyz,axis=1)
    val=np.column_stack((1/speed**3,np.ones(len(speed))))
    index=np.column_stack([((2*np.log(speed))-CENTERS[0])/STEP]*2)
    ones=np.ones((len(speed),1))
    hist=accumulate(index,val,ones,ones,ones,len(CENTERS))
    y=np.exp(log_curves(hist,.02)[:,:,0])
    y/=np.trapz(y,GRID,axis=1)[:,None]
    vals=np.vstack([truth,y])
    cdf=cumulative_trapezoid(vals,GRID,axis=1,initial=0)
    diff=np.max(abs(cdf[1:]-cdf[0]),axis=1)
    print("analytic, transformed, missing Jacobian",stats(vals)[:,2])
    print("CDF discrepancies",diff)
    assert diff[0]<.002 and diff[1]>.1


def axes(pairs):
    rng=np.random.Generator(np.random.PCG64(108))
    for record in pairs:
        A,B,T=transform(record)
        N=15
        common=rng.normal(0,30000,(N,3))
        v=rng.normal(0,300,(N,3))
        f=rng.uniform(.2,.8,size=N)
        # Recover center-of-mass velocities in the two local observing frames.
        a=(common+v*(1-f)[:,None]) @ record.basis[0].T
        b=(common-v*f[:,None]) @ record.basis[1].T
        pm=(b[:,:2]/record.dist[1]-a[:,:2]/record.dist[0])/K
        rv=b[:,2]-a[:,2]
        y=np.column_stack((-pm[:,0]*K*record.d,pm[:,1]*K*record.d,rv))
        fitted,det=solve(A,B,f,y-common @ T.T)
        np.testing.assert_allclose(v,fitted,rtol=0,atol=3e-10)
        z=np.stack([(1-h)*A+h*B for h in f])
        np.testing.assert_allclose(abs(np.linalg.det(z)),det,rtol=0,atol=1e-13)
    print("full coordinate inversion",len(pairs)*N)


def geometry(pairs):
    grid=Grid()
    for r in pairs:
        u=uniforms(9,849+r.i)
        base=draws(r,grid,u)
        x,y=locations(r,base)
        # Uniform rescaling leaves the mass fractions unchanged.
        other=draws(r,grid,u,mass=r.mass*1.5)
        a,b=locations(r,other)
        np.testing.assert_allclose((x-a)*STEP,np.log(1.5),rtol=0,atol=1e-11)
        np.testing.assert_allclose(b,y,rtol=1e-10,atol=1e-10)
        # Reverse the sense of the radial term and reflect E about pi.
        u[:,10]=1-u[:,10]
        mirror=draws(r,grid,u,orientation_sign=1)
        xa,ya=locations(r,mirror)
        np.testing.assert_allclose(x,xa,rtol=0,atol=1e-8)
        np.testing.assert_allclose(y,ya,rtol=1e-9,atol=1e-8)
    print("scale and polarity checks",len(pairs)*len(u)*len(CASES))


def phase():
    # Does seven-step Newton iteration agree with changing variable to E?
    # Probe the exact initialization in the pinned code, on a finite mesh.
    M=np.linspace(0,np.pi,20001)
    worst=0.
    for e in np.linspace(0,.98,99):
        v=M+e*np.sin(M)+.5*e**2*np.sin(2*M)
        for _ in range(7):
            v-=(v-e*np.sin(v)-M)/(1-e*np.cos(v))
        worst=max(worst,abs(v-e*np.sin(v)-M).max())
    print("max Kepler residual",worst)
    assert worst<1e-10


if __name__=="__main__":
    data=catalog(Path(sys.argv[1]))
    axes(data)
    geometry(data)
    toy()
    phase()
