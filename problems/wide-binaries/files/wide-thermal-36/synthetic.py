"""Test the reduced density against independently generated Kepler orbits."""
from pathlib import Path
import sys
from math import pi,sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri,betainc
from scipy.stats import qmc

from orbit_data import E_LOW,E_HIGH,write


# Synthetic tests in units of v_c(s) and s. Angle, observed velocity,
# component errors, observed normalized depth, its error and gravity.
CASES=[
    (.61,[.54,-.24,.32],[.30,.27,.41],.35,.68,1.),
    (-2.33,[.21,.61,-.34],[.21,.36,.32],-.42,1.1,1.8),
    (1.49,[.42,.05,.12],[.28,.22,.25],1.62,.74,.7),
    (-.52,[-.57,.23,.43],[.35,.30,.24],-1.80,.53,1.4),
]


def unif(d,seed,n):
    return np.clip(qmc.Sobol(d,scramble=True,seed=seed).random_base2(n),1e-14,1-1e-14)


def elements(u,low,high,wrong=False):
    e=np.sqrt(low**2+u[:,0]*(high**2-low**2))
    M=2*pi*u[:,1]
    E=M
    if not wrong:
        a=np.zeros(len(E))
        b=np.full(len(E),2*pi)
        for _ in range(45):
            m=.5*(a+b)
            left=m-e*np.sin(m)<M
            a=np.where(left,m,a)
            b=np.where(left,b,m)
        E=.5*(a+b)
        assert np.max(abs(E-e*np.sin(E)-M))<1e-12
    # Convert to true anomaly by the half-angle identity.
    true=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    omega=(2*u[:,2]-1)*(2*pi)
    phi=omega+true
    i=np.arccos(2*u[:,3]-1)*np.where(u[:,4]>.5,1.,-1.)
    X=np.cos(phi)
    Y=np.sin(phi)*np.cos(i)
    Z=-np.sin(phi)*np.sin(i)
    # Tangent vector to a Kepler ellipse from differentiating the radius.
    k=e*np.sin(true)/(1+e*np.cos(true))
    rdir=np.column_stack([X,Y,Z])
    deriv=np.column_stack([-np.sin(phi),np.cos(phi)*np.cos(i),-np.cos(phi)*np.sin(i)])
    vdir=(k[:,None]*rdir+deriv)/np.sqrt(1+k*k)[:,None]
    P=np.hypot(X,Y)
    F=2-(1-e**2)/(1+e*np.cos(true))
    return rdir,vdir,P,F


def forward(elements0,case):
    r,v,P,F=elements0
    angle,y,se,z0,width,gamma=case
    dif=np.arctan2(r[:,1],r[:,0])-angle
    theta=np.arctan(np.tan(dif))
    c,s=np.cos(theta),np.sin(theta)
    sky=r[:,0]*c+r[:,1]*s
    sky2=-r[:,0]*s+r[:,1]*c
    side=np.sign(sky*np.cos(angle)+sky2*np.sin(angle))
    assert np.max(abs(sky*np.sin(angle)-sky2*np.cos(angle)))<2e-14
    rot=np.column_stack((c*v[:,0]+s*v[:,1],-s*v[:,0]+c*v[:,1],v[:,2]))
    scale=np.sqrt(gamma*F*P)
    pred=scale[:,None]*rot
    def weight(yhat):
        return np.exp(-.5*(np.sum(((yhat-y)/se)**2,axis=1)+((r[:,2]/P-z0)/width)**2))
    axis=weight(pred)
    pred[:,:2]*=side[:,None]
    direct=weight(pred)
    return axis.mean(),direct.mean(),np.mean(side==1)


def reduced(u,case,low,high):
    angle,y,se,z0,width,gamma=case
    v=y+ndtri(u[:,:3])*se
    z=2*u[:,3]-1
    p=np.sqrt(1-z*z)
    q=gamma*p
    f=np.sum(v*v,axis=1)/q
    h=(np.maximum(0.,2-f)/q)**1.5/pi**2
    h*=np.exp(-.5*((z/p-z0)/width)**2)
    h*=(2*pi)**1.5*np.prod(se)/(high**2-low**2)
    terms=[]
    for side in (1,-1):
        r=np.column_stack([side*p*np.cos(angle),side*p*np.sin(angle),z])
        ang2=np.sum(np.cross(r,v)**2,axis=1)
        ecc2=1-(2-f)*ang2/q
        terms.append(np.mean(h*((ecc2>low**2)&(ecc2<high**2))))
    return .5*sum(terms),terms[0]


def diagnostics(elems):
    r,v,p,f=elems
    t=(v*r).sum(axis=1)
    # For the untrimmed thermal prior, F/2 and (1+t)/2 are independent
    # Beta(3/2,5/2) and uniform respectively. The measured angle is held fixed.
    s=f*p
    x=np.arange(1,20)/20.
    cdf=np.array([np.mean(f<=2*u) for u in x])
    return np.r_[f.mean(),np.mean(f**2),np.mean(t**2),np.mean(f*t*t),
                 np.mean(s),np.max(abs(cdf-betainc(1.5,2.5,x)))]


def main(dest,power=17,batches=8):
    dest.mkdir(parents=True,exist_ok=True)
    for q in [.01,.1,1.,3.,90.]:
        x,err=quad(lambda r:4*pi*r*r*(max(0.,2-r*r/q)/q)**1.5/pi**2,
                   0.,sqrt(2*q),epsabs=1e-13,epsrel=1e-13)
        assert abs(x-1)<1e-11
    tests=[]
    stats=[]
    for k in range(batches):
        u=unif(5,4800+k,power)
        w=unif(4,6100+k,power)
        correct=diagnostics(elements(u,0,1))
        wrong=diagnostics(elements(u,0,1,True))
        stats.append([k,*correct,*wrong])
        for tag,low,high in [("full",0,1),("public",E_LOW,E_HIGH),("short",.35,.80)]:
            z=elements(u,low,high)
            for j,c in enumerate(CASES):
                m,d,p=forward(z,c)
                b,e=reduced(w,c,low,high)
                tests.append([tag,k,j+1,m,b,d,e,p])
    target=np.array([.75,.75,1/3,.25,3*pi/16,0])
    empirical=np.mean(np.asarray(stats)[:,1:7],axis=0)
    bad=np.mean(np.asarray(stats)[:,7:],axis=0)
    print("moments (including mean mesh CDF gap)",empirical,"uniform E",bad)
    assert max(abs(empirical-target))<.002 and abs(bad[0]-1)<.002
    assert abs(bad[0]-target[0])>.20
    summary=[]
    for tag in ("full","public","short"):
        for j in range(len(CASES)):
            vals=np.array([row[3:] for row in tests if row[0]==tag and row[2]==j+1])
            m,b,d,e,p=vals.mean(axis=0)
            dev1=(b-m)/m
            dev2=(e-d)/d
            se1=(vals[:,1]-vals[:,0]).std(ddof=1)/sqrt(batches)/m
            se2=(vals[:,3]-vals[:,2]).std(ddof=1)/sqrt(batches)/d
            summary.append([tag,j+1,m,b,d,e,dev1,dev2,se1,se2,p])
            print(tag,j+1,"relative discrepancies, SE and side +",np.round([dev1,dev2,se1,se2,p],7))
            assert abs(dev1)<.015 and abs(dev2)<.015 and abs(p-.5)<.004
    write(dest/"synthetic.csv","prior case forward_axis reduced_axis forward_direct reduced_direct "
          "axis_relative direct_relative axis_se direct_se plus_fraction",summary)
    write(dest/"moments.csv","batch F F2 cos2 F_cos2 relative_speed2 cdf_error "
          "wrong_F wrong_F2 wrong_cos2 wrong_F_cos2 wrong_speed2 wrong_cdf",stats)


if __name__=="__main__":
    main(Path(sys.argv[1]))
