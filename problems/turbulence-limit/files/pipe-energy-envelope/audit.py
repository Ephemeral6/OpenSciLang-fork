"""Controls on the variational inequality and checks at sampled archive modes."""
from fractions import Fraction as F
from pathlib import Path
import io
import sys
import zipfile
import h5py
import mpmath as mp
import numpy as np
from enclosure import (log_bounds,certify,lower,weights,UNIT,PI_HIGH,
                       mean_cost,enclosing_peak)
from cost import rows,save


def real(x):
    if isinstance(x,F):
        return mp.mpf(x.numerator)/x.denominator
    return mp.mpf(float(x))


def scalar(a,b,q,v,length):
    if not q:
        return 2*v*(a-b)**2/length
    h=q/mp.sqrt(v)
    return 2*h*v*((a*a+b*b)*mp.coth(h*length)-2*a*b/mp.sinh(h*length))


def analytic_controls():
    assert mp.pi<real(PI_HIGH)
    # Positive and negative tests of the sharp cost from independent quadrature.
    answer=[]
    for q in (0,1,5):
        for sign in (1,-1):
            a,b,v=mp.mpf(2),mp.mpf(sign),mp.mpf(".5")
            h=q/mp.sqrt(v)
            def f(t):
                if not q:
                    return a*(1-t)+b*t
                return (a*mp.sinh(h*(1-t))+b*mp.sinh(h*t))/mp.sinh(h)
            def direct(g):
                return 2*mp.quad(lambda t:v*mp.diff(g,t)**2+q*q*g(t)**2,[0,1])
            cost=direct(f)
            corr=direct(lambda x:f(x)+x*(1-x))
            wall=scalar(a,abs(b),q,v,1)
            assert abs(cost-scalar(a,b,q,v,1))<mp.mpf("1e-44")
            assert abs(corr-cost-(2*v/3+mp.mpf(q*q)/15))<mp.mpf("1e-44")
            assert abs(cost-wall)<mp.mpf("1e-44") if sign==1 else cost>wall
            answer.append(dict(q=q,sign=sign,aligned_floor=float(wall),
                               direct=float(cost),with_bump=float(corr)))
    # F and T bounds including zero and both sides of the transition.
    for t in np.r_[0.,np.logspace(-9,4,209)]:
        z=real(t)
        F1,T1=weights(lower(t*t))
        assert real(F1)<=(z/mp.tanh(z) if t else 1)
        assert real(T1)<=z*mp.tanh(z)
    # Laminar unit-radius pipe with U+=R_tau*(1-r^2)/2, R_b=R_tau^2/2.
    previous=0
    for n in (16,32,64,128,256):
        r=np.arange(1,n+1,dtype=float)/n
        u=100*(1-r*r)
        lengths=[log_bounds(a,b) for a,b in zip(r,r[1:])]
        val=sum(map(int,mean_cost(u,lengths)))/UNIT
        assert previous<val<20000
        previous=val
    assert previous>19999
    # Piecewise linear tent through (0,0), (1/2,1), (1,0) has cost 8.
    assert enclosing_peak(F(0),F(0),F(1),F(8))==(1,1)
    return answer


def subset(raw,out):
    all_rows=rows(out,"shells")
    answer=[]
    for tab in rows(out,"costs"):
        c=tab["case"]
        saved=[r for r in all_rows if r["case"]==c]
        largest=0
        count=0
        with zipfile.ZipFile(raw/("Retau_"+c+".zip")) as bundle:
            with h5py.File(io.BytesIO(bundle.read("Pipe_Re"+c+"_energy_spectra.h5")),"r") as h:
                r=h["R"][:].ravel()
                n=int(h["Nz"][0,0])
                u=F(float(h["u_tau"][0,0]))
                selected=[0,1,len(r)//2,len(r)-2]
                near=[int(z["shell"]) for z in saved if int(z["in_window"])]
                selected.extend([min(near),near[len(near)//2],max(near)])
                for k in ("rr","tt","zz"):
                    for direction in ("kt","kz"):
                        A=h["E"+k+"_"+direction]
                        for j in sorted(set(selected)):
                            ratio=mp.log(real(r[j+1])/real(r[j]))
                            lengths=[log_bounds(r[j],r[j+1])]
                            assert real(lengths[0][0])<=ratio<=real(lengths[0][1])
                            v=float(saved[j][k+"_alpha"])
                            for m in (1,2,len(A)//3,len(A)-1):
                                a=float(A[m,j])
                                b=float(A[m,j+1]) if j+1<len(r)-1 else 0.
                                if direction=="kt":
                                    prob=F(1)/u**2
                                    actual=real(prob)
                                    q=real(m-(k!="zz"))
                                    w=float(q)
                                    alpha=v
                                else:
                                    prob=F(2*n,n-1)/PI_HIGH**2/u**2
                                    actual=mp.mpf(2*n)/(n-1)/mp.pi**2/real(u)**2
                                    q=real(r[j])*m/5
                                    w=float(lower(r[j]*lower(m/5)))
                                    alpha=1-v
                                exact=actual*scalar(mp.sqrt(real(a)),mp.sqrt(real(b)),q,real(alpha),ratio)
                                cost=int(certify(np.array([[a],[b]]),np.array([[w]]),
                                                 lengths,np.array([alpha]),prob)[0])
                                assert 0<=mp.mpf(cost)/UNIT<=exact,(c,j,k,m)
                                largest=max(largest,float(exact-mp.mpf(cost)/UNIT))
                                count+=1
        answer.append(dict(case=c,points=count,max_abs_slack=largest))
    return answer


def report(previous,out):
    earlier=rows(previous,"between")
    costs=rows(out,"costs")
    gaps=rows(out,"gaps")
    check=[]
    for tab in costs:
        c=tab["case"]
        old=next(r for r in earlier if r["case"]==c and r["factor"]=="100")
        L=int(old["L"])
        s=F(old["s0"])
        assert L>=10*float(old["D"]) and 0<s-F(1,L)<s+F(1,L)<1
        # Only the analytic lower bound L/2 from the previous study is needed.
        floor=F(1,10**6)*L**2*(s-F(1,L))
        total=int(tab["Reb"])
        assert floor>total
        candidates=[r for r in gaps if r["case"]==c]
        def maximum(name):
            return max(float(r["variance_hi"]) for r in candidates if r["rule"]==name)
        verify=max((r for r in candidates if r["rule"]=="full"),key=lambda x:float(x["variance_hi"]))
        check.append(dict(case=c,Reb=total,L=L,gradient_gt=int(floor),
                          ratio_gt=int(100*floor/total)/100,none=maximum("none"),
                          mean=maximum("nominal_mean"),radial=maximum("radial"),
                          near=maximum("near"),full=maximum("full"),perturbed=maximum("perturb_mean"),
                          first_y=verify["y0"],last_y=verify["y1"]))
    return check


def run(raw,previous,out):
    mp.mp.dps=65
    save(out,"controls",analytic_controls())
    cases=subset(raw,out)
    save(out,"sample",cases)
    print("interval checks",cases,flush=True)
    save(out,"summary",report(previous,out))


if __name__=="__main__":
    run(*[Path(q) for q in sys.argv[1:4]])
