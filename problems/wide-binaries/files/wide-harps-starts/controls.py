"""Positive, negative and implementation controls for pilot.py and stretch.py."""
from pathlib import Path
import sys
import numpy as np
from pilot import problem,other_start,dispersed,target,forward,write
from stretch import inputs,sample


def reference(a,d):
    # A second description using literal tangent angles, no folded coefficients.
    e,i,omega,f,b,g=a.T
    inside=(e>.001)&(e<.999)&(abs(i)<180)&(i!=0)&(abs(omega)<360)&(abs(f)<360)
    inside&=(abs(b)<1)&(abs(g)<1)
    i,omega,f=np.deg2rad([i,omega,f])
    phi=omega+f
    angle=np.arctan(-(np.cos(phi)+e*np.cos(omega))/(np.sin(phi)+e*np.sin(omega)))
    u=np.tan(phi)*np.cos(i)
    sky=d[1]/d[0]
    theta=np.arctan((u-sky)/(1+u*sky))
    x=np.cos(phi)
    y=np.sin(phi)*np.cos(i)
    z=-np.sin(phi)*np.sin(i)
    p=np.hypot(x,y)
    vf=2-(1-e*e)/(1+e*np.cos(f))
    speed=d[2]*np.sqrt(10.**(2*g+b)*p*vf)
    vx=-abs(np.cos(angle))*np.sign(np.sin(phi)+e*np.sin(omega))*speed
    vy=vx*np.tan(angle)*np.cos(i)
    vz=-vx*np.tan(angle)*np.sin(i)
    mu=np.column_stack((np.cos(theta)*vx+np.sin(theta)*vy,
                        np.cos(theta)*vy-np.sin(theta)*vx,vz))
    obs=np.column_stack([mu,z/p])
    errors=np.r_[d[6:9],d[10]]
    res=(obs-np.r_[d[3:6],d[9]])/errors
    prior=np.log(e*(1-e*e)**1.5*abs(np.sin(i))/(1+e*np.cos(f))**2)
    return np.where(inside,prior-.5*((res*res).sum(axis=1)+(b/.021)**2),-np.inf),obs


def geometry(data):
    r,grid,d=data
    rng=np.random.default_rng(8190)
    q,v,l,side=dispersed(r,rng,4096,True)
    x=rng.uniform([.001,-180,-360,-360,-1,-1],[.999,180,360,360,1,1],(8192,6))
    allq=np.vstack([q,x,grid,other_start(r)])
    scores,values=reference(allq,d)
    new=np.asarray([forward(t,d) for t in allq])
    joint=np.asarray([target(t,d) for t in allq])
    delta=np.max(abs(values-new[:,:4])/(1+abs(values)))
    rel=np.max(abs(scores-joint)/(1+abs(scores)))
    inverse_error=np.max(abs(np.column_stack([v,l])-new[:len(q),:4]))
    print("geometry",len(allq),delta,rel,inverse_error)
    assert delta<1.e-8 and rel<1.e-8 and inverse_error<1.e-7
    assert np.all(np.sign(new[:len(q),5]-.5)==side)
    for j,a,b in [(0,.001,.999),(1,-180,180),(2,-360,360),(3,-360,360),(4,-1,1),(5,-1,1)]:
        for c in (a,b):
            t=grid.copy()
            t[j]=c
            assert target(t,d)==-np.inf
    # The original angle ranges include two copies each. Changing copies
    # preserves the density without altering the signed inclination.
    alt=q.copy()
    alt[:,2:4]-=360*np.sign(q[:,2:4])
    z=np.array([target(t,d) for t in alt])
    periodic=np.max(abs(z-joint[:len(q)]))
    assert periodic<1.e-8
    return [["forward_relative",len(allq),delta],["logp_relative",len(allq),rel],
            ["orbit_roundtrip",len(q),inverse_error],["periodic",len(q),periodic]]


def one_step(data):
    r,_,d=data
    n=200
    x=dispersed(r,np.random.default_rng(50),n)
    maxerr=0
    wrong=0
    accepts=0
    for seed in range(80,144):
        k,partner,z,u=inputs(seed)(n)
        start=x.copy()
        wrong_x=x.copy()
        for half in range(2):
            sl=slice(half*n//2,(half+1)*n//2)
            ix=k[sl]
            other=k[(1-half)*(n//2)+partner[sl]]
            for y,exponent in [(start,5),(wrong_x,0)]:
                trial=y[other]+z[sl,None]*(y[ix]-y[other])
                take=np.zeros(len(ix),bool)
                keep=(trial[:,0]>.001)&(trial[:,0]<.999)
                if keep.any():
                    base=reference(y[ix[keep]],d)[0]
                    val=reference(trial[keep],d)[0]
                    take[keep]=np.log(u[sl][keep])<val-base+exponent*np.log(z[sl][keep])
                y[ix[take]]=trial[take]
        y,_,_,w,_,_=sample(x,d,seed,1,0,1,1,True)
        maxerr=max(maxerr,np.max(abs(y-start)))
        wrong+=np.sum((y!=wrong_x).any(axis=1))
        accepts+=np.sum((y!=x).any(axis=1))
    print("64 one-step checks, omitted exponent discrepancies",maxerr,wrong,accepts)
    assert maxerr<1.e-11 and wrong>0
    return [["one_step_abs",64*n,maxerr],["wrong_exponent",64*n,wrong],["accepted",64*n,accepts]]


def normal():
    # The Gaussian equilibrium has E[X]=0, covariance I and positive
    # acute probability 1/2 to the displayed precision.
    init=np.random.default_rng(201).normal(4.,1.5,(200,6))
    y,frames,c,stats,changes,_=sample(init,np.empty(0),202,30000,10000,20,10000,True)
    a=frames.reshape(-1,6)
    cov=np.cov(a.T)
    small=max(abs(a.mean(axis=0)))
    gap=np.max(abs(cov-np.eye(6)))
    positive=abs(np.mean(c==0)-.5)
    print("standard normal",len(a),small,gap,positive)
    assert max(small,gap,positive)<.03
    return [["gaussian_mean",len(a),small],["gaussian_cov",len(a),gap],
            ["gaussian_fraction",len(a),positive]]


if __name__=="__main__":
    data=problem(Path(sys.argv[1]))
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    result=geometry(data)+one_step(data)+normal()
    write(out/"controls.csv","test n error_or_count",result)
