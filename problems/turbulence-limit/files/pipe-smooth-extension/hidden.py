"""Evaluate fixed mean-square hidden axial perturbations.

The record derives analytic bounds without quadrature. This file adds
exact small polynomial integrals and scaled quadrature on all real grids.
"""
from fractions import Fraction as F
import io
import math
from pathlib import Path
import sys
import zipfile
import h5py
import numpy as np
from check_field import rows,save


def toy(L):
    # s*=1/2, samples s=1/4 and 3/4. Integrate from -1/2 to 1/2 in t.
    # The prefactor for the square is (1+2t)(1-2t)^4(1-16t^2)^2.
    p=[1]
    for factor in [[1,2]]+[[1,-2]]*4+[[1,0,-16]]*2:
        new=[0]*(len(p)+len(factor)-1)
        for i,c in enumerate(factor):
            for j,x in enumerate(p):
                new[i+j]+=c*x
        p=new
    # I_n=integral of (1-t^2)^n. Integrate d(t(1-t^2)^n) once.
    N=2*L**2
    current=tail=F(1)
    seq=[]
    for n in range(1,N+5):
        tail*=F(3,4)
        current=(tail+2*n*current)/(2*n+1)
        if n>=N:
            seq.append(current)
    total=F(0)
    for j,c in enumerate(p[::2]):
        total+=c*sum((-1)**i*math.comb(j,i)*seq[i] for i in range(j+1))
    assert L>=13 and 0<total*L<5
    return total


def profile(q,u,delta,L):
    # q=L(s-u). Use differences of exact rational inputs before rounding.
    t=np.asarray(q)/L
    ans=np.prod(1+t[...,None]/np.array(list(map(float,delta))),axis=-1)
    poly=(1+t/float(u))*(1-t/float(1-u))**4*ans**2
    return poly*np.exp((2*L**2)*np.log1p(-t*t))


def scaled_integral(u,delta,L,order):
    # Composite Gauss quadrature on the scaled interval.
    x,w=np.polynomial.legendre.leggauss(order)
    lo=max(-9,-float(u)*L)
    hi=min(9,float(1-u)*L)
    a,b=np.linspace(lo,hi,19)[:-1],np.linspace(lo,hi,19)[1:]
    q=(a+b)[:,None]/2+(b-a)[:,None]*x/2
    return float(np.sum(((b-a)/2)*(profile(q,u,delta,L)@w)))


def run(raw,out):
    calibration=[]
    for L in (16,24,32,64):
        exact=toy(L)*L
        ref=scaled_integral(F(1,2),[F(1,4),F(-1,4)],L,32)
        discrepancy=abs(ref-float(exact))
        assert discrepancy<1.e-13
        calibration.append(dict(L=L,scaled_exact_rounded=float(exact),
                                quadrature=ref,abs_error=discrepancy,
                                denominator_bits=exact.denominator.bit_length()))
    save(out,"toys",calibration)
    results=[]
    illustrations=[]
    for tab in rows(out,"rings"):
        c=tab["case"]
        with zipfile.ZipFile(raw/("Retau_"+c+".zip")) as z:
            p=np.loadtxt(io.BytesIO(z.read("PIPE_Re"+c+"_RMS.dat")))
            with h5py.File(io.BytesIO(z.read("Pipe_Re"+c+"_energy_spectra.h5")),"r") as h:
                allr=h["R"][:].ravel()[::-1]
        loc=(p[:,2]>=5)&(p[:,2]<=40)
        grid=[F(float(v))**2 for v in allr[loc]]
        for rec in rows(out,"between"):
            if rec["case"]!=c:
                continue
            u,L=F(rec["s0"]),int(rec["L"])
            delta=[u-x for x in grid]
            assert min(L*u,L*(1-u))>=9
            a,b=[scaled_integral(u,delta,L,t) for t in (16,32)]
            assert abs(a-b)<1.e-12
            value=L*1.e-6/b
            assert value>float(rec["variance_floor"])
            results.append(dict(case=c,factor=rec["factor"],L=L,scaled_norm=b,
                                abs_difference=abs(a-b),added_variance=value))
            if c=="1K" and int(rec["factor"])<=100:
                half=min(abs(d) for d in delta)
                for step in range(-600,601):
                    x=step/(600*int(rec["factor"]))
                    # Only x=-1 and +1 are sampled endpoints. Zoom at larger L.
                    f=0. if abs(x)==1 else profile(float(half*L)*x,u,delta,L)
                    illustrations.append(dict(factor=rec["factor"],x=x,variance=value*f))
    save(out,"numerical",results)
    save(out,"example",illustrations)
    print("max scaled difference",max(r["abs_difference"] for r in results))
    print("Y998",[(t["factor"],t["added_variance"]) for t in results if t["case"]=="1K"])


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
