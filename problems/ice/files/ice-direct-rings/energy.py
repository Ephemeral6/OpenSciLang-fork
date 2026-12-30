"""Independent TIP4P analytic Cartesian and rotation-vector derivatives."""
from time import perf_counter
import numpy as np
from numba import njit
from scipy.optimize import minimize

OH=0.9572
ANGLE=np.deg2rad(104.52)/2
C=OH*np.cos(ANGLE)
S=OH*np.sin(ANGLE)


def unit(x):
    r=np.linalg.norm(x,axis=-1,keepdims=True)
    assert np.all(r>1.e-12)
    return x/r


def rigid(mols):
    a,b=(unit(mols[:,i]-mols[:,0]) for i in (1,2))
    middle=unit(a+b)
    side=unit(a-b)
    return np.stack([C*middle+S*side,C*middle-S*side,.15*middle],axis=1)


@njit
def interactions(o,p):
    n=len(o)
    h=np.zeros((n,3,3))
    lennard=np.zeros((n,3))
    total=0.
    coeff=1389.3526*.52*.52
    for i in range(n):
        for j in range(i):
            dx=o[i,0]-o[j,0]
            dy=o[i,1]-o[j,1]
            dz=o[i,2]-o[j,2]
            v=1./(dx*dx+dy*dy+dz*dz)
            v3=v*v*v
            rep=2510400.*v3*v3
            atr=2552.24*v3
            local=rep-atr
            f=(-12*rep+6*atr)*v
            for l in range(3):
                g=f*(o[i,l]-o[j,l])
                lennard[i,l]+=g
                lennard[j,l]-=g
            for a in range(3):
                for b in range(3):
                    x=p[i,a,0]-p[j,b,0]
                    y=p[i,a,1]-p[j,b,1]
                    z=p[i,a,2]-p[j,b,2]
                    inv=1./np.sqrt(x*x+y*y+z*z)
                    en=coeff*(-2 if a==2 else 1)*(-2 if b==2 else 1)*inv
                    local+=en
                    d=-en*inv*inv
                    h[i,a,0]+=x*d
                    h[i,a,1]+=y*d
                    h[i,a,2]+=z*d
                    h[j,b,0]-=x*d
                    h[j,b,1]-=y*d
                    h[j,b,2]-=z*d
            total+=local
    return total,lennard,h


def pose(origin,base,v,locked):
    n=len(origin)
    rotations=v[:3*n].reshape(n,3)
    o=origin if locked else origin+v[3*n:].reshape(n,3)
    size=np.sum(rotations**2,axis=1)[:,None]
    theta=np.sqrt(size)
    A=np.sinc(theta/np.pi)
    B=.5*np.sinc(theta/(2*np.pi))**2
    D=np.where(size<1.e-6,1/6-size/120+size*size/5040,(1-A)/np.maximum(size,1.e-6))
    t=rotations[:,None,:]
    r=np.cross(t,base)
    offsets=base+A[:,:,None]*r+B[:,:,None]*np.cross(t,r)
    positions=o[:,None,:]+offsets
    energy,lj,site=interactions(o,positions)
    move=lj+site.sum(axis=1)
    torque=np.cross(offsets,site).sum(axis=1)
    k=np.cross(rotations,torque)
    # Transpose of the left Jacobian of the exponential map.
    rotate=torque-B*k+D*np.cross(rotations,k)
    gradient=rotate.ravel() if locked else np.r_[rotate.ravel(),move.ravel()]
    atoms=np.concatenate((o[:,None,:],positions[:,:2]),axis=1)
    return energy,gradient,atoms,float(np.max(np.abs(torque))),float(np.max(np.abs(move)))


def evaluate(mols):
    r=pose(mols[:,0],rigid(mols),np.zeros(6*len(mols)),False)
    return r[0],r[3],r[4]


def relax(initial,locked):
    start=perf_counter()
    mols=initial.copy()
    history=[]
    for epoch in range(3):
        o=mols[:,0].copy()
        base=rigid(mols)
        init=np.zeros(len(mols)*(3 if locked else 6))
        def objective(v):
            return pose(o,base,v,locked)[:2]
        result=minimize(objective,init,method="L-BFGS-B",jac=True,
                        options=dict(maxiter=1400,maxcor=14,maxls=42,gtol=2.e-6,ftol=1.e-16))
        history.append((result.nit,result.nfev,result.status))
        val,g,mols,tau,f=pose(o,base,result.x,locked)
        if tau<1.e-4 and (locked or f<1.e-4):
            break
    assert np.isfinite(val) and np.all(np.isfinite(mols))
    if locked:
        assert np.array_equal(mols[:,0],initial[:,0])
    return mols,dict(energy=val,max_torque=tau,max_force=f,
                     converged=int(tau<1.e-4 and (locked or f<1.e-4)),
                     calls=sum(h[1] for h in history),iterations=sum(h[0] for h in history),
                     status=" ".join(str(h[2]) for h in history),
                     seconds=perf_counter()-start)
