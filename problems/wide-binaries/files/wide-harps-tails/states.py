"""Orbit inputs, folded angular coordinates, copies and a geometric test."""
from pathlib import Path
from hashlib import sha256
from math import sin,cos,hypot
import sys
import io
import zlib
import zipfile
import numpy as np
from numba import njit
from scipy.special import ndtri,betaincinv
from scipy.stats import qmc

HERE=Path(__file__).resolve().parent
for name in ("wide-harps-32","wide-harps-starts"):
    sys.path.insert(0,str(HERE.parent/name))
from pilot32 import catalog,rows,write
from pilot import GRID,HASH,DEG,inverse,forward,target
from posterior import quantiles
from harps import original

FIELDS=("eccen","inc","phi0","delphi","logfM","Gam")
IDS=(17,22)
TURN={17:2,22:1}
LEVELS=(0.,.02,.10)
BATCHES=8


def problem(root,i):
    r=catalog(root)[i-1]
    t=original(root)[i-1]
    assert i in IDS
    path=root/GRID
    assert sha256(path.read_bytes()).hexdigest()==HASH
    a=rows(path)[i-1]
    assert a["source_id_A"]==t["source_id1"]
    start=np.array([float(a[k]) for k in "eccen inc phi0 delphi fM Gam".split()])
    d=np.r_[r.sky,r.vc,r.y,r.sigma,r.ell,r.width]
    return r,start,d


def read(root,i,fields=FIELDS):
    t=original(root)[i-1]
    meta={r["parameter"]:r for r in rows(HERE/"members.csv") if int(r["pilot"])==i}
    assert tuple(meta)==FIELDS
    x=np.empty((2000000,len(fields)))
    for j,k in enumerate(fields):
        a=meta[k]
        assert (a["gaia_a"],a["gaia_b"])==(t["source_id1"],t["source_id2"])
        assert a["member"]==f"HARPS/{k}_{a['gaia_a']}_HARPS_general_run2.npy"
        path=root/a["file"]
        if path.exists():
            raw=path.read_bytes()
        else:
            with zipfile.ZipFile(root/"HARPS.zip") as file:
                u=file.getinfo(a["member"])
                assert u.header_offset==int(a["start"]) and u.file_size==16000128
                raw=file.read(u)
        assert len(raw)==int(a["bytes"])==16000128
        assert f"{zlib.crc32(raw):08x}"==a["crc32"] and sha256(raw).hexdigest()==a["sha256"]
        y=np.load(io.BytesIO(raw),allow_pickle=False)
        assert y.shape==(len(x),) and y.dtype==np.float64 and np.isfinite(y).all()
        x[:,j]=y
    return x


def turns(r,x):
    eta=np.rad2deg(np.arctan2(r.sky[1]*np.cos(np.deg2rad(x[:,1])),r.sky[0]))
    a=x[:,2]+x[:,3]-eta
    k=np.rint(a/360.).astype(int)
    return k,a-360*k


@njit
def factors(x,d):
    values=np.empty((len(x),10))
    for j,a in enumerate(x):
        assert np.isfinite(target(a,d))
        vx,vy,vz,l,p,plus=forward(a,d)
        speed=hypot(hypot(vx,vy),vz)
        sign=1. if plus else -1.
        z=l*p
        dot=(sign*p*(d[0]*vx+d[1]*vy)+z*vz)/speed
        F=2-(1-a[0]**2)/(1+a[0]*cos(a[3]*DEG))
        ez=(F-1)*z-F*dot*vz/speed
        err=((vx-d[3])/d[6])**2+((vy-d[4])/d[7])**2+((vz-d[5])/d[8])**2
        values[j,0]=p
        values[j,1]=z
        values[j,2]=F
        values[j,3]=dot
        values[j,4]=sign
        values[j,5]=ez
        values[j,6]=speed
        values[j,7]=err
        values[j,8]=vz/speed
        values[j,9]=vx
        assert abs(ez+a[0]*sin(a[1]*DEG)*sin(a[2]*DEG))<2e-10
        assert abs(F*(2-F)*(1-dot*dot)+a[0]**2-1)<2e-10
    return values


def location(r,v,z,side):
    p=np.sqrt(1-z*z)
    h=np.column_stack((p*side*r.sky[0],p*side*r.sky[1],z))
    speed=np.linalg.norm(v,axis=1)
    c=(v*h).sum(axis=1)/speed
    hy=z*v[:,0]-h[:,0]*v[:,2]
    hz=h[:,0]*v[:,1]-h[:,1]*v[:,0]
    sector=(hy<0)&((hz>0) if r.i==17 else (hz<0))
    subset=sector&(side>0)&(z<0)
    return speed,p,c,sector,subset


def copy_test(r,x,z,c,ez,side):
    k,t=turns(r,x)
    assert np.all((abs(t)<90)==(side>0))
    sector=(x[:,1]<0)&((x[:,1]>-90) if r.i==17 else (x[:,1]<-90))
    sub=sector&(side>0)&(z<0)
    keep=sub&(k==TURN[r.i])
    positive=(x[:,2]>0)&(x[:,3]>0)
    # Equivalent on this negative-depth, negative-inclination slice.
    geo=sub&((c<0)&(ez<0) if r.i==17 else c>0)
    if r.i==17:
        assert np.all(positive[keep])
        np.testing.assert_array_equal(geo,keep)
    else:
        # With outward motion nu in (0,180) and phi in (180,360),
        # the canonical positive angles have their sum in (180,360).
        np.testing.assert_array_equal(geo,keep&positive&(x[:,3]<180))
    return sector,sub,keep,geo


def sample(r,batch,power):
    seed=np.random.SeedSequence([22171,r.i,batch]).generate_state(1)[0]
    u=qmc.Sobol(7,scramble=True,seed=int(seed)).random_base2(power)
    u=np.clip(u,1e-14,1-1e-14)
    v=r.y+r.sigma*ndtri(u[:,:3])
    b=.021*ndtri(u[:,3])
    z=2*u[:,4]-1.
    F=2*betaincinv(1.5,2.5,u[:,5])
    side=np.where(u[:,6]>.5,1.,-1.)
    speed,p,c,sector,sub=location(r,v,z,side)
    ez=(F-1)*z-F*c*v[:,2]/speed
    x=inverse(r,v,b,z,F,side)
    w=(r.vc/speed)**3*np.exp(-.5*((z/p-r.ell)/r.width)**2)
    w*=((x[:,0]>.001)&(x[:,0]<.999)&(abs(b)<1)&(abs(x[:,5])<1))
    k,t=turns(r,x)
    assert np.all((abs(t)<90)==(side>0))
    first,second,kept,geo=copy_test(r,x,z,c,ez,side)
    np.testing.assert_array_equal(first,sector)
    np.testing.assert_array_equal(second,sub)
    # Multiplicity among all four native representatives for the archived k.
    count=(k==TURN[r.i]).astype(int)+2*(k-1==TURN[r.i])+(k-2==TURN[r.i])
    # The positive copies are drawn here. Joint weight of all matching
    # native representatives is count / 4. Test by enumerating copies.
    ex=np.zeros(len(x),int)
    for a,bias in ((0,0),(0,360),(360,0),(360,360)):
        tmp=x.copy()
        tmp[:,2]-=a
        tmp[:,3]-=bias
        ex+=turns(r,tmp)[0]==TURN[r.i]
    np.testing.assert_array_equal(ex,count)
    np.testing.assert_allclose(ez,-x[:,0]*np.sin(np.deg2rad(x[:,1]))*np.sin(np.deg2rad(x[:,2])),
                               atol=2e-10,rtol=0)
    used=w>0
    chi2=np.sum(((v-r.y)/r.sigma)**2,axis=1)
    # Keep individually selected physical states once. Account for angle
    # copy probabilities in the nonnegative integer multiplicity column.
    return np.column_stack([x,p,z,F,c,side,ez,speed,chi2,w,sector,sub,count,geo])[used]


def unroll(a):
    e,i,o,n,b,g,p,z,F,c,side,ez,speed,chi,w,sector,sub,count,geo=a.T
    vals=dict(Gamma=g,P=p,F=F,e=e,omega=o,nu=n,inc=i,Z=z,cosine=c,
              ez=ez,speed=speed,b=b,chi2=chi)
    return vals,{"full":w,"inclination":w*sector,"depth_sky":w*sub,
                 "raw_turn":w*sub*count/4,"geometry":w*geo/4}
