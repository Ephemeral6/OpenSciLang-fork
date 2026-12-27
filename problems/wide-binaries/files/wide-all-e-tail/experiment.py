"""Numerical illustration only. The proof does not depend on this program."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.stats import qmc


def orbit(e,E,mu,phi):
    # GM=a=1, ellipse in XY. The line of sight has polar cosine mu.
    c,s=np.cos(E),np.sin(E)
    f=np.sqrt(1-e*e)
    r=1-e*c
    nx=np.sqrt(1-mu**2)*np.cos(phi)
    ny=np.sqrt(1-mu**2)*np.sin(phi)
    los_r=nx*(c-e)+ny*f*s
    los_v=(-nx*s+ny*f*c)/r
    g=np.sqrt(np.maximum(0,r*r-los_r**2))
    v2=(s*s+f*f*c*c)/r**2
    assert np.max(abs(v2*r-(1+e*c)))<1e-9
    return r,g,g*np.maximum(0,v2-los_v*los_v)


def run(out):
    for e,E,mu,phi,expect in [(0,0,1,0,1),(.9,0,1,0,1.9),(.9,np.pi,1,0,.1),
                              (.9,0,0,0,0),(.9,0,0,np.pi/2,0)]:
        assert abs(orbit(e,E,mu,phi)[2]-expect)<1e-12
    values={}
    for seed in range(981,997):
        a,E,mu,phi=qmc.Sobol(4,scramble=True,seed=seed).random_base2(16).T
        E=E*2*np.pi
        mu=2*mu-1
        phi=phi*2*np.pi
        for e in [0,.44,.5,.55,.6,.65,.7,.75,.8,.85,.9,.92,.94,.96,.98,.99,.999,.9999]:
            r,g,u2=orbit(e,E,mu,phi)
            flag=u2>1.44
            if e<=.44:
                assert not flag.any()
            for x in (0.,.1,.3,.56):
                take=g>=x
                weight=r*take
                p=weight[flag].sum()/weight.sum()
                if x==.56:
                    assert p==0
                values.setdefault(("conditional",e,x),[]).append(p)
            if e==.9999:
                separation=(5000+25*a)*g
                weight=r*((separation>=500)&(separation<=1000))
                values.setdefault(("narrow",e,""),[]).append(weight[flag].sum()/weight.sum())
    with out.open("x",encoding="ascii",newline="") as h:
        w=csv.writer(h,lineterminator="\n")
        w.writerow(["law","eccentricity","cutoff","probability","batch_se"])
        for key,series in values.items():
            w.writerow([*key,f"{np.mean(series):.10f}",f"{np.std(series,ddof=1)/4:.10f}"])
        print("maximum conditional estimate",max(np.mean(v) for k,v in values.items() if k[0]=="conditional"))
        print("narrow",np.mean(values["narrow",.9999,""]))


if __name__=="__main__":
    run(Path(sys.argv[1]))
