"""Check the actual two tables, finite differences and an alternative 1-D CDF integral."""
import csv
from math import acos,asin,cos,pi,radians,sin,sqrt,hypot
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad

from tables import catalog,AU,PC


def tail(t,d):
    # Conditional on z, the cosine between orbit radius and the north pole.
    # |n.r| < sqrt(1 - t^2 (1-z^2)) gives ratio > t.
    d=abs(d)
    def integrand(z):
        b=1-t*t*(1-z*z)
        if b<=0:
            return 0.
        c=z*sin(d)
        u=sqrt(max(0,1-z*z))*cos(d)
        if u<=0:
            return float(abs(c)<sqrt(b))
        def clamp(x):
            return min(1.,max(-1.,x))
        return (acos(clamp((-sqrt(b)-c)/u))-acos(clamp((sqrt(b)-c)/u)))/pi
    # Split where the bound on the cosine crosses either extremum.
    splits=[]
    if t>1:
        splits.append(sqrt(1-1/t**2))
    for sign in (-1,1):
        a=abs(t+sign*sin(d))
        splits.append(a/hypot(a,cos(d)))
    return quad(integrand,0.,1.,points=splits,epsabs=5e-11,epsrel=5e-11,limit=500)[0]


def main(root,out):
    data=catalog(root)
    with (out/"projection.csv").open(encoding="utf-8") as f:
        pdf={int(r["id"]):r for r in csv.DictReader(f)}
    errors,derivs=[],[]
    for r in data:
        t=r.gaia
        a=radians(float(t["ra_a"]))
        b=radians(float(t["ra_b"]))
        d=radians(float(t["dec_a"]))
        e=radians(float(t["dec_b"]))
        central=2*asin(sqrt(sin((d-e)/2)**2+cos(d)*cos(e)*sin((a-b)/2)**2))
        assert abs(central-r.great)<1e-14
        for tol,tag in [(.05,"outside_5pct"),(.005,"outside_halfpct"),(r.code,"outside_code")]:
            prob=tail(1+tol,d)+(1-tail(1-tol,d) if tol<1 else 0)
            errors.append(abs(prob-float(pdf[r.i][tag])))
        assert abs(tail(1,d)-.5)<1e-9
        s1,s2=float(t["parallax_a"]),float(t["parallax_b"])
        def measurement(x,y):
            return 500*(1/x+1/y)*central*PC/AU
        h=1e-5
        delta=[]
        for dx,dy in [(h*float(t["parallax_error_a"]),0),(0,h*float(t["parallax_error_b"]))]:
            delta.append((measurement(s1+dx,s2+dy)-measurement(s1-dx,s2-dy))/(2*h))
        derivs.append(abs(hypot(*delta)/measurement(s1,s2)-r.frac))
    print("projection",len(errors),max(errors),"relative width",len(derivs),max(derivs))
    assert max(errors)<1e-8 and max(derivs)<1e-9


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
