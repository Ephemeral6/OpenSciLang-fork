"""Finite differences of the unlinearized response and counterexamples."""
from pathlib import Path
import sys
import numpy as np
from archive import CASES, save
from model import inputs, predict, score, LENGTHS


def interp(x,z,t,anchor):
    # Lagrange form, fixing the stencil when perturbing the evaluation point.
    j = int(np.argmin(abs(x-anchor)))
    a,b,c = x[j-1:j+2]
    return (z[j-1]*(t-b)*(t-c)/((a-b)*(a-c))+
            z[j]*(t-a)*(t-c)/((b-a)*(b-c))+
            z[j+1]*(t-a)*(t-b)/((c-a)*(c-b)))


def curve(a,g,t,y,E,U,L,re,r=4):
    velocity = a*interp(U[:,0],U[:,1],t*a,t)
    spec = a*a*interp(y,E,t*a,t)
    s = 2*np.pi*re/(np.arange(1,len(spec)+1)*a**g)
    return velocity,np.array([sum(spec/(1+(s/ell)**r)) for ell in L])


def central(h,g,t,y,E,U,L,re):
    a,b = curve(1+h,g,t,y,E,U,L,re)
    c,d = curve(1-h,g,t,y,E,U,L,re)
    return (b-d)/(a-c)


def controls():
    # U=1+y, only E_2=1+y^2, s_2=1 at the central cutoff.
    y = np.array([.55,.8,1.,1.35,1.6])
    E = np.column_stack([np.zeros(5),1+y*y])
    U = np.column_stack([y,1+y])
    L = np.array([np.pi/2,np.pi,np.pi*2])
    W,B,_ = predict(1.,y,E,U,L,1.)
    assert abs(B["full"][1]-5/3) < 1e-13
    assert abs(B["height"][1]-1.) < 1e-13
    assert abs(B["reverse"][1]-1/3) < 1e-13
    records = []
    for g, model in [(1,"full"),(0,"height"),(-1,"reverse")]:
        slope = central(1e-5,g,1.,y,E,U,L,1.)
        assert np.max(abs(slope-B[model])) < 2e-8
        losses = {name:np.sum((slope-B[name])**2) for name in ("full","height","reverse")}
        assert min(losses,key=losses.get) == model
        records.append(dict(true=g, expected=B[model][1], actual=slope[1], **losses))
    return records


def main(cache,out):
    save(out/"controls.csv", controls())
    rows = []
    for c in CASES:
        t,y,E,U,re,rad,v,d = inputs(c,cache,None)
        W,B,_ = predict(t,y,E,U,LENGTHS,re)
        b, err, _ = score(v[:4],d,W,B)
        for g, model in [(1,"full"),(0,"height"),(-1,"reverse")]:
            slope = central(1e-5,g,t,y,E,U,LENGTHS,re)
            assert max(abs(slope-b[model])) < 1e-7
            for i,L in enumerate(LENGTHS):
                # Direct real/imaginary sums with the opposite representation of the filter.
                w = 1/(1+(2*np.pi*re/(L*np.arange(1,len(d)+1)))**4)
                num = 0.
                for k in range(4):
                    residual = (sum(w*d[:,k])-slope[i]*v[k])
                    num += residual.real**2+residual.imag**2
                assert abs(num-err[model][i]) < 1e-8
                rows.append(dict(case=c,length=L,model=model,analytic=b[model][i],finite=slope[i],
                                 slope_gap=abs(slope[i]-b[model][i]),error_gap=abs(num-err[model][i])))
    save(out/"finite.csv",rows)
    print(len(rows),max(r["slope_gap"] for r in rows), max(r["error_gap"] for r in rows))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
