"""Native six-coordinate target and inverse posterior-based initializations."""
from pathlib import Path
from hashlib import sha256
import sys
from math import sin,cos,sqrt,log,exp,pi
import numpy as np
from numba import njit

BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/"wide-harps-53"))
from harps import overlap,write,rows

DEG=pi/180.
LN10=log(10.)
GRID="gaia_purewb_3D_valueadded_harpscorr_perspective_gridsol_general.csv"
HASH="4439ad1830903703b3dbe05a665b11d8d9f905b850399dca3e7b7dd809dd735d"


def problem(root):
    entry,t,r=overlap(root)[53]
    assert entry==1
    path=root/GRID
    assert sha256(path.read_bytes()).hexdigest()==HASH
    row=rows(path)[0]
    assert row["source_id_A"]==t["source_id1"]
    start=np.array([float(row[k]) for k in "eccen inc phi0 delphi fM Gam".split()])
    return r,start,np.r_[r.sky,r.vc,r.y,r.sigma,r.ell,r.width]


@njit
def forward(a,d):
    e=a[0]
    i=a[1]*DEG
    w=a[2]*DEG
    f=a[3]*DEG
    b=a[4]
    g=a[5]
    x=cos(w+f)
    y=sin(w+f)
    c=cos(i)
    s=sin(i)
    p=sqrt(x*x+c*c*y*y)
    # cos(theta)>0 is the principal arctan chart. No directed sign penalty.
    dot=x*d[0]+y*c*d[1]
    ct=abs(dot)/p
    st=(y*c*d[0]-x*d[1])/p
    if dot<0:
        st=-st
    vx=-(y+e*sin(w))
    vy=x+e*cos(w)
    den=1+e*cos(f)
    scale=d[2]*sqrt(exp(LN10*(2*g+b))*p/den)
    return (scale*(ct*vx+st*c*vy),scale*(ct*c*vy-st*vx),-scale*s*vy,
            -s*y/p,p,dot>0)


@njit
def target(a,d):
    if len(d)==0:
        # Standard Gaussian control, with exactly the same transition code.
        return -.5*(a @ a)
    e,i,w,f,b,g=a
    if not (.001<e<.999 and 0<abs(i)<180 and abs(w)<360 and abs(f)<360
            and abs(b)<1 and abs(g)<1):
        return -np.inf
    v=forward(a,d)
    chi=((v[0]-d[3])/d[6])**2+((v[1]-d[4])/d[7])**2+((v[2]-d[5])/d[8])**2
    chi+=((v[3]-d[9])/d[10])**2+(b/.021)**2
    return (-.5*chi+log(e)+log(abs(sin(i*DEG)))+1.5*log(1-e*e)
            -2*log(1+e*cos(f*DEG)))


def inverse(r,v,b,z,F,side):
    """Invert radius direction and velocity to the signed orbital angles."""
    p=np.sqrt(1-z*z)
    pos=np.column_stack([p*side*r.sky[0],p*side*r.sky[1],z])
    speed=np.linalg.norm(v,axis=1)
    unit=v/speed[:,None]
    t=(unit*pos).sum(axis=1)
    h=np.cross(pos,unit)
    h/=np.linalg.norm(h,axis=1)[:,None]
    inc=np.sign(h[:,1])*np.arccos(h[:,2].clip(-1,1))
    theta=np.arctan(h[:,0]/h[:,1])
    rot=pos[:,0]*np.sin(theta)+pos[:,1]*np.cos(theta)
    X=pos[:,0]*np.cos(theta)-pos[:,1]*np.sin(theta)
    Y=rot*np.cos(inc)-z*np.sin(inc)
    phi=np.arctan2(Y,X)
    ecc=np.sqrt(np.maximum(0.,1-F*(2-F)*(1-t*t)))
    nu=np.arctan2(t*np.sqrt(F*(2-F)*(1-ecc*ecc)),F-1-ecc*ecc)
    gam=np.log10(speed/r.vc)-.5*(np.log10(p*F)+b)
    params=np.column_stack([ecc,np.rad2deg(inc),np.rad2deg(phi-nu)%360.,
                            np.rad2deg(nu)%360.,b,gam])
    return params


def dispersed(r,rng,count,record=False,size=65536):
    """Weighted resampling without replacement for dispersed starts.
    These finite sample initial conditions need not be stationary.
    """
    v=r.y+r.sigma*rng.normal(size=(size,3))
    b=.021*rng.normal(size=size)
    z=rng.uniform(-1,1,size=size)
    F=2*rng.beta(1.5,2.5,size=size)
    side=rng.choice([-1.,1.],size=size)
    pos=inverse(r,v,b,z,F,side)
    pos[:,2:4]-=360*rng.integers(2,size=(size,2))
    p=np.sqrt(1-z*z)
    w=np.exp(-.5*((z/p-r.ell)/r.width)**2)*(r.vc/np.linalg.norm(v,axis=1))**3
    w*=(abs(b)<1)&(pos[:,0]>.001)&(pos[:,0]<.999)&(abs(pos[:,5])<1)
    idx=rng.choice(size,count,replace=False,p=w/w.sum())
    if record:
        return pos[idx],v[idx],z[idx]/p[idx],side[idx]
    return pos[idx]


def other_start(r):
    # Fit velocity exactly, depth zero, positive directed sky sign, F=3/4.
    y=inverse(r,r.y[None,:],np.zeros(1),np.zeros(1),np.array([.75]),np.ones(1))
    assert -90<y[0,1]<0
    return y[0]
